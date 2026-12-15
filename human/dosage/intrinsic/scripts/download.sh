#!/usr/bin/env bash
# Fetch raw inputs into raw/ and log each to raw/downloads.tsv.
# Usage: scripts/download.sh [name ...]   (no args = everything)
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p raw
LOG=raw/downloads.tsv
[[ -f $LOG ]] || printf 'file\turl\tdownloaded\tbytes\tmd5\n' > $LOG

get() {  # get <dest> <url> [gzip|mobidb]
  local dest=raw/$1 url=$2
  case ${3:-} in
    gzip)   curl -gsSL --fail --retry 3 -m 3600 "$url" | gzip -c > "$dest" || return 1 ;;
    mobidb) python3 -I scripts/fetch_mobidb.py | gzip -c > "$dest" || return 1 ;;
    *)      curl -gsSL --fail --retry 3 -m 3600 -o "$dest" "$url" || return 1 ;;
  esac
  grep -v "^$1	" $LOG > $LOG.tmp || true; mv $LOG.tmp $LOG
  printf '%s\t%s\t%s\t%s\t%s\n' "$1" "$url" "$(date +%F)" \
    "$(stat -f %z "$dest")" "$(md5 -q "$dest")" >> $LOG
  echo "ok $1"
}

GCS=https://storage.googleapis.com/public-download-files
MOBI='https://mobidb.org/api/download_page?proteome=UP000005640&reviewed=true&format=json&projection=acc,length,gene,prediction-disorder-th_50,prediction-disorder-mobidb_lite,prediction-disorder-alphafold'
OHNO='http://ohnologs.curie.fr/cgi-bin/DownloadBrowse.cgi?crit=[0]&opt=pairs'
# Ensembl BioMart (June 2026 archive): human paralog pairs, protein-coding genes
PARA='https://jun2026.archive.ensembl.org/biomart/martservice?query=%3C%3Fxml+version%3D%221.0%22+encoding%3D%22UTF-8%22%3F%3E%3C%21DOCTYPE+Query%3E%3CQuery+virtualSchemaName%3D%22default%22+formatter%3D%22TSV%22+header%3D%221%22+uniqueRows%3D%221%22%3E%3CDataset+name%3D%22hsapiens_gene_ensembl%22+interface%3D%22default%22%3E%3CFilter+name%3D%22biotype%22+value%3D%22protein_coding%22%2F%3E%3CAttribute+name%3D%22ensembl_gene_id%22%2F%3E%3CAttribute+name%3D%22hsapiens_paralog_ensembl_gene%22%2F%3E%3CAttribute+name%3D%22hsapiens_paralog_perc_id%22%2F%3E%3CAttribute+name%3D%22hsapiens_paralog_perc_id_r1%22%2F%3E%3CAttribute+name%3D%22hsapiens_paralog_subtype%22%2F%3E%3C%2FDataset%3E%3C%2FQuery%3E'

src() {
  case $1 in
    hgnc) echo "hgnc_complete_set.txt|$GCS/hgnc/tsv/tsv/hgnc_complete_set.txt" ;;
    mane) echo "MANE.GRCh38.summary.txt.gz|https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz" ;;
    mane_prot) echo "MANE.GRCh38.ensembl_protein.faa.gz|https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" ;;
    mobidb) echo "mobidb_human_reviewed.jsonl.gz|$MOBI|mobidb" ;;
    corum) echo "corum_human.txt|https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt" ;;
    complexportal) echo "complexportal_9606.tsv|https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv" ;;
    humap) echo "humap3_complexes.csv|http://humap3.proteincomplexes.org/static/downloads/humap3/hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv" ;;
    huri) echo "HuRI.tsv|https://interactome-atlas.org/data/HuRI.tsv" ;;
    huri_space) echo "HuRI_paper_SuppTable1_space.txt|https://raw.githubusercontent.com/CCSB-DFCI/HuRI_paper/master/data/processed/Supplementary%20Table%201.txt" ;;
    string) echo "string_9606.protein.links.detailed.v12.0.txt.gz|https://stringdb-downloads.org/download/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz" ;;
    string_alias) echo "string_9606.protein.aliases.v12.0.txt.gz|https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz" ;;
    gene2pubmed) echo "gene2pubmed.gz|https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz" ;;
    lambert) echo "DatabaseExtract_v_1.01.csv|https://humantfs.ccbr.utoronto.ca/download/v_1.01/DatabaseExtract_v_1.01.csv" ;;
    goa) echo "goa_human.gaf.gz|https://current.geneontology.org/annotations/goa_human.gaf.gz" ;;
    go) echo "go-basic.obo|https://purl.obolibrary.org/obo/go/go-basic.obo" ;;
    hcop_yeast) echo "hcop_human_s.cerevisiae_fifteen_column.txt.gz|$GCS/hcop/human_s.cerevisiae_hcop_fifteen_column.txt.gz" ;;
    hcop_zf) echo "hcop_human_zebrafish_fifteen_column.txt.gz|$GCS/hcop/human_zebrafish_hcop_fifteen_column.txt.gz" ;;
    sgd) echo "sgd_phenotype_data.tab|https://downloads.yeastgenome.org/curation/literature/phenotype_data.tab" ;;
    ohno_zf) echo "ohnologs_drerio.Pairs.Strict.3R.txt|$OHNO&org=drerio&wgd=3R" ;;
    paralogs) echo "ensembl_paralogs.tsv|$PARA" ;;
    ncbi_orthologs) echo "gene_orthologs.gz|https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz" ;;
    vgnc) echo "all_vgnc_gene_set_All.tsv.gz|$GCS/vgnc/tsv/all/all_vgnc_gene_set_All.tsv|gzip" ;;
    *) echo "unknown source $1" >&2; return 1 ;;
  esac
}
ALL="hgnc mane mane_prot mobidb corum complexportal humap huri huri_space string string_alias gene2pubmed lambert goa go hcop_yeast hcop_zf sgd ohno_zf paralogs ncbi_orthologs vgnc"

if [[ $# -gt 0 ]]; then names=("$@"); else names=($ALL); fi
for n in "${names[@]}"; do
  IFS='|' read -r dest url mode <<< "$(src "$n")"
  get "$dest" "$url" "$mode" || echo "FAILED $n"
done
