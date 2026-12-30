"""Verify the input snapshots and independently check the combined tables."""
from pathlib import Path
import csv
import hashlib
import statistics
import zipfile
import math

def rows(path):
    with open(path, newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream,delimiter="\t")

for row in rows("manifest.tsv"):
    path=Path(row["path"])
    assert path.stat().st_size==int(row["bytes"]), path
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row["sha256"], path
    if path.suffix==".xlsx":
        with zipfile.ZipFile(path) as book:
            assert book.testzip() is None, path

data={r["hgnc_id"]:r for r in rows("derived/sensitivity.tsv")}
assert len(data)==19360
assert len(set((r["hgnc_id"],r["study"],r["cell"]) for r in rows("derived/screens.tsv")))==259714
hit=set()
for gene,row in data.items():
    p=[float(row["pct_"+s]) for s in ["sack","argos","hesc"] if row["pct_"+s]!="NA"]
    assert len(p)==int(row["n_studies"])
    assert all(0<=v<=1 for v in p)
    if len(p)>1:
        assert math.isclose(float(row["mean_pct"]),statistics.mean(p))
    else:
        assert row["mean_pct"]=="NA"
    if len(p)==3 and min(p)>=0.90:
        hit.add(gene)
assert hit=={r["hgnc_id"] for r in rows("derived/consistent_hits.tsv")}
assert len(hit)==61
print("Verified 8 inputs, 19,360 genes, 259,714 unique screen records and 61 consistent hits.")
