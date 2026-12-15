#!/usr/bin/env python3
"""Extract protein-coding GFF3 gene tables, representative RefSeq CDSs, and minimap2
CDS-to-CDS alignments against scored human HGNC genes for human T2T and five primates.
Run from human/dosage/intrinsic/ (invoked automatically by scripts/10_primates.R).
"""
import gzip
import os
import re
import subprocess
import sys
import tempfile
import time
from urllib.parse import unquote

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
OUT_DIR = os.path.join("raw", "primate_prep")

SPECIES = [
    ("human",        "9606", "human/T2T/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff",
     "human/human_fasta.tar.zst", "T2T/GCF_009914755.1_T2T-CHM13v2.0_cds_from_genomic.fna"),
    ("chimp",        "9598", "chimp/GCF_028858775.2_NHGRI_mPanTro3-v2.1_pri_genomic.gff",
     "chimp/chimp_fasta.tar.zst", "GCF_028858775.2_NHGRI_mPanTro3-v2.1_pri_cds_from_genomic.fna"),
    ("bonobo",       "9597", "bonobo/GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri_genomic.gff.gz",
     "bonobo/bonobo_fasta.tar.zst", "GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri_cds_from_genomic.fna"),
    ("gorilla",      "9595", "gorilla/GCF_029281585.2_NHGRI_mGorGor1-v2.1_pri_genomic.gff",
     "gorilla/gorilla_fasta.tar.zst", "GCF_029281585.2_NHGRI_mGorGor1-v2.1_pri_cds_from_genomic.fna"),
    ("pongo_abelii", "9601", "pongo_abelii/GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri_genomic.gff",
     "pongo_abelii/pongo_abelii_fasta.tar.zst", "GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri_cds_from_genomic.fna"),
    ("macaque",      "9544", "macaque/GCF_049350105.2_T2T-MMU8v2.0_genomic.gff",
     "macaque/macaque_fasta.tar.zst", "GCF_049350105.2_T2T-MMU8v2.0_cds_from_genomic.fna"),
]

MIN_INTRON_BP = 30
LOC_INTERVAL_RE = re.compile(r"(\d+)\.\.>?<?(\d+)")


def count_coding_exons(header):
    """Count CDS exons from RefSeq [location=...], ignoring <30 bp frameshift splits."""
    m = re.search(r"\[location=([^\]]+)\]", header)
    if not m:
        return 1
    coords = sorted((int(a), int(b)) for a, b in LOC_INTERVAL_RE.findall(m.group(1)))
    if not coords:
        return 1
    n_exons = 1
    prev_end = coords[0][1]
    for s, e in coords[1:]:
        if s - prev_end - 1 >= MIN_INTRON_BP:
            n_exons += 1
        if e > prev_end:
            prev_end = e
    return n_exons


def stream_tar_cds(tar_rel, member):
    tar_path = os.path.join(ROOT, tar_rel)
    proc = subprocess.Popen(
        ["tar", "--zstd", "-xOf", tar_path, member],
        stdout=subprocess.PIPE,
        text=True,
    )
    hdr = None
    chunks = []
    for line in proc.stdout:
        if line.startswith(">"):
            if hdr is not None:
                yield hdr, "".join(chunks)
            hdr = line.rstrip("\n")
            chunks = []
        else:
            chunks.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(chunks)
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"tar failed ({rc}) for {tar_rel}:{member}")


def extract_species_cds_by_geneid(tar_rel, member):
    """Pick one representative CDS per NCBI GeneID: prefer NP_ over XP_, then longest CDS."""
    best = {}  # gene_id -> (is_np, length, protein_id, n_exons, seq)
    for hdr, seq in stream_tar_cds(tar_rel, member):
        if "[pseudo=true]" in hdr:
            continue
        mg = re.search(r"GeneID:(\d+)", hdr)
        if not mg:
            continue
        gid = mg.group(1)
        mp = re.search(r"\[protein_id=([^\]]+)\]", hdr)
        prot = mp.group(1) if mp else ""
        is_np = prot.startswith("NP_")
        cand = (is_np, len(seq), prot, count_coding_exons(hdr), seq)
        prev = best.get(gid)
        if prev is None or (cand[0], cand[1]) > (prev[0], prev[1]):
            best[gid] = cand
    return best


def parse_gff_protein_coding_genes(gff_rel):
    path = os.path.join(ROOT, gff_rel)
    op = gzip.open if path.endswith(".gz") else open
    rows = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            attr_str = cols[8]
            if "gene_biotype=protein_coding" not in attr_str:
                continue
            attrs = {}
            for item in attr_str.split(";"):
                k, sep, v = item.partition("=")
                if sep:
                    attrs[k] = v
            if attrs.get("gene_biotype") != "protein_coding":
                continue
            gff_id = unquote(attrs.get("ID", ""))
            symbol = unquote(attrs.get("Name", attrs.get("gene", "")))
            syn = unquote(attrs.get("gene_synonym", ""))
            desc = unquote(attrs.get("description", "")).replace("\t", " ")
            dbx = attrs.get("Dbxref", "").split(",") if "Dbxref" in attrs else []
            gid = ""
            hgnc = ""
            vgnc = ""
            for x in dbx:
                if x.startswith("GeneID:"):
                    gid = x[7:]
                elif x.startswith("HGNC:HGNC:"):
                    hgnc = x[5:]
                elif x.startswith("HGNC:"):
                    hgnc = x
                elif x.startswith("VGNC:VGNC:"):
                    vgnc = x[5:]
                elif x.startswith("VGNC:"):
                    vgnc = x
            rows.append((
                gff_id, symbol, gid, hgnc, vgnc, syn,
                cols[0], cols[3], cols[4], cols[6], desc,
            ))
    return rows


def union_len(intervals):
    if not intervals:
        return 0
    iv = sorted(intervals)
    total = 0
    cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce:
            if e > ce:
                ce = e
        else:
            total += ce - cs
            cs, ce = s, e
    return total + (ce - cs)


def overlap_frac(s, e, intervals):
    span = e - s
    if span <= 0:
        return 1.0
    ov = 0
    for a, b in intervals:
        lo = max(s, a)
        hi = min(e, b)
        if hi > lo:
            ov += hi - lo
    return ov / span


def run_minimap2_cds(target_fa, query_fa, out_tsv, threads=8, self_mode=False):
    cmd = [
        "minimap2", "-c", "-k12", "-w4", "-A2", "-B4", "-O6,24", "-E2,1",
        "-r500,2000", "-m30", "-s40", "--secondary=yes", "-N", "50", "-p", "0.7",
        "-t", str(threads), target_fa, query_fa,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    by_pair = {}
    for line in res.stdout.splitlines():
        c = line.split("\t")
        if c[4] != "+":
            continue
        q, qlen, qs, qe = c[0], int(c[1]), int(c[2]), int(c[3])
        t, tlen, ts, te = c[5], int(c[6]), int(c[7]), int(c[8])
        if self_mode and q == t:
            continue
        nmatch, alen = int(c[9]), int(c[10])
        by_pair.setdefault((q, t, qlen, tlen), []).append((nmatch, alen, qs, qe, ts, te))

    with open(out_tsv, "w") as out:
        q_col = "hgnc_id_1" if self_mode else "ncbi_gene_id"
        t_col = "hgnc_id_2" if self_mode else "hgnc_id"
        out.write(f"{q_col}\t{t_col}\tnmatch\talen\tcds_ident\tcds_qcov\tcds_tcov\n")
        for (q, t, qlen, tlen), blocks in by_pair.items():
            blocks.sort(key=lambda b: b[0], reverse=True)
            q_iv = []
            t_iv = []
            tot_m = 0
            tot_a = 0
            for nm, al, qs, qe, ts, te in blocks:
                if overlap_frac(qs, qe, q_iv) < 0.20 and overlap_frac(ts, te, t_iv) < 0.20:
                    q_iv.append((qs, qe))
                    t_iv.append((ts, te))
                    tot_m += nm
                    tot_a += al
            if tot_a == 0:
                continue
            ident = tot_m / tot_a
            qcov = union_len(q_iv) / qlen if qlen else 0.0
            tcov = union_len(t_iv) / tlen if tlen else 0.0
            if self_mode:
                if ident < 0.90 or max(qcov, tcov) < 0.90 or min(qcov, tcov) < 0.70:
                    continue
            else:
                if ident < 0.60 or max(qcov, tcov) < 0.20:
                    continue
            out.write(f"{q}\t{t}\t{tot_m}\t{tot_a}\t{ident:.5f}\t{qcov:.5f}\t{tcov:.5f}\n")


def main():
    t0 = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    threads = os.cpu_count() or 8

    # Load HGNC gene table (genes.tsv)
    entrez_to_hgnc = {}
    sym_to_hgnc = {}
    all_hgnc = set()
    with open("genes.tsv") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            hid, sym, entrez = p[0], p[1], p[3]
            all_hgnc.add(hid)
            sym_to_hgnc[sym] = hid
            if entrez != "NA":
                entrez_to_hgnc[entrez] = hid

    # Also read human T2T GFF first so T2T GeneID -> HGNC Dbxref links are included
    human_t2t_rows = parse_gff_protein_coding_genes(SPECIES[0][2])
    for _, sym, gid, hgnc, _, _, _, _, _, _, _ in human_t2t_rows:
        if gid and hgnc in all_hgnc and gid not in entrez_to_hgnc:
            entrez_to_hgnc[gid] = hgnc

    # Build reference CDS database across scored/HGNC human genes (T2T first, then GRCh38 supplement)
    t2t_cds_by_gid = extract_species_cds_by_geneid(SPECIES[0][3], SPECIES[0][4])
    human_ref_cds = {}  # hgnc_id -> (source, is_np, length, prot, n_exons, seq)

    for hdr, seq in stream_tar_cds(SPECIES[0][3], SPECIES[0][4]):
        if "[pseudo=true]" in hdr:
            continue
        mg = re.search(r"GeneID:(\d+)", hdr)
        ms = re.search(r"\[gene=([^\]]+)\]", hdr)
        mp = re.search(r"\[protein_id=([^\]]+)\]", hdr)
        gid = mg.group(1) if mg else ""
        sym = ms.group(1) if ms else ""
        prot = mp.group(1) if mp else ""
        hid = entrez_to_hgnc.get(gid) or sym_to_hgnc.get(sym)
        if not hid:
            continue
        cand = ("T2T", prot.startswith("NP_"), len(seq), prot, count_coding_exons(hdr), seq)
        prev = human_ref_cds.get(hid)
        if prev is None or (cand[1], cand[2]) > (prev[1], prev[2]):
            human_ref_cds[hid] = cand

    missing_hgnc = all_hgnc - set(human_ref_cds.keys())
    for hdr, seq in stream_tar_cds("human/GRCh38.tar.zst", "GRCh38/GCF_000001405.40_GRCh38.p14_cds_from_genomic.fna"):
        if "[pseudo=true]" in hdr:
            continue
        mg = re.search(r"GeneID:(\d+)", hdr)
        ms = re.search(r"\[gene=([^\]]+)\]", hdr)
        mp = re.search(r"\[protein_id=([^\]]+)\]", hdr)
        gid = mg.group(1) if mg else ""
        sym = ms.group(1) if ms else ""
        prot = mp.group(1) if mp else ""
        hid = entrez_to_hgnc.get(gid) or sym_to_hgnc.get(sym)
        if not hid or hid not in missing_hgnc:
            continue
        cand = ("GRCh38", prot.startswith("NP_"), len(seq), prot, count_coding_exons(hdr), seq)
        prev = human_ref_cds.get(hid)
        if prev is None or (cand[1], cand[2]) > (prev[1], prev[2]):
            human_ref_cds[hid] = cand

    with open(os.path.join(OUT_DIR, "human_cds_meta.tsv"), "w") as out:
        out.write("hgnc_id\tcds_source\tprotein_id\tcds_len_bp\tn_cds_exons\n")
        for hid in sorted(human_ref_cds):
            src, _, length, prot, nex, _ = human_ref_cds[hid]
            out.write(f"{hid}\t{src}\t{prot}\t{length}\t{nex}\n")

    print(f"[prep] Human HGNC reference CDSs: {len(human_ref_cds)}/{len(all_hgnc)} ({time.time()-t0:.1f}s)", file=sys.stderr)

    with tempfile.TemporaryDirectory() as tmp:
        human_fa = os.path.join(tmp, "human_hgnc_cds.fna")
        with open(human_fa, "w") as out:
            for hid in sorted(human_ref_cds):
                out.write(f">{hid}\n{human_ref_cds[hid][5]}\n")

        # Self-alignment for >=90% human paralog neighborhoods (catches genes without Ensembl IDs too)
        run_minimap2_cds(
            human_fa, human_fa,
            os.path.join(OUT_DIR, "human_self_paralog90.tsv"),
            threads=threads, self_mode=True,
        )

        for sp, taxid, gff_rel, tar_rel, cds_member in SPECIES:
            ts = time.time()
            gff_rows = human_t2t_rows if sp == "human" else parse_gff_protein_coding_genes(gff_rel)
            cds_by_gid = t2t_cds_by_gid if sp == "human" else extract_species_cds_by_geneid(tar_rel, cds_member)

            genes_tsv = os.path.join(OUT_DIR, f"{sp}_genes.tsv")
            with open(genes_tsv, "w") as out:
                out.write(
                    "gff_id\tsymbol\tncbi_gene_id\thgnc_dbxref\tvgnc_dbxref\tgene_synonym\t"
                    "seqid\tstart\tend\tstrand\tdescription\tprotein_id\tcds_len_bp\tn_cds_exons\n"
                )
                for r in gff_rows:
                    gid = r[2]
                    cds_info = cds_by_gid.get(gid)
                    prot = cds_info[2] if cds_info else "NA"
                    clen = str(cds_info[1]) if cds_info else "NA"
                    nex = str(cds_info[3]) if cds_info else "NA"
                    vals = [x if x != "" else "NA" for x in r] + [prot if prot else "NA", clen, nex]
                    out.write("\t".join(vals) + "\n")

            sp_fa = os.path.join(tmp, f"{sp}_cds.fna")
            target_gids = {r[2] for r in gff_rows if r[2] and r[2] in cds_by_gid}
            with open(sp_fa, "w") as out:
                for gid in sorted(target_gids):
                    out.write(f">{gid}\n{cds_by_gid[gid][4]}\n")

            run_minimap2_cds(
                human_fa, sp_fa,
                os.path.join(OUT_DIR, f"{sp}_cds_hits.tsv"),
                threads=threads, self_mode=False,
            )
            print(
                f"[prep] {sp:12s}: {len(gff_rows):5d} PC gene loci, "
                f"{len(target_gids):5d} distinct GeneIDs with CDS ({time.time()-ts:.1f}s)",
                file=sys.stderr,
            )


if __name__ == "__main__":
    main()
