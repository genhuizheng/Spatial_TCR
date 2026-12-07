#!/usr/bin/env python3
"""Download selected SCP1348 Slide-seqV2 h5ad files from the paper's CELLxGENE collection (02b01703-bf1b-48de-b99a-23bef8cccc81)
into a new, empty directory, check the byte size against the curation API value in metadata/scp1348_cellxgene.tsv, and write
sha256 + a provenance TSV. Existing files are never overwritten (a file of the right size is kept and only hashed).

NOT run automatically: downloading needs the user's explicit approval.
  python scripts/cellxgene_download.py --pucks 220215_11,220215_13,220215_14,220408_07,220408_08,220408_12,220408_09
  -> data/raw/cellxgene_02b01703/<dataset_version_id>.h5ad, provenance.tsv
"""
import argparse
import hashlib
import os
import sys
import time
import urllib.request

import pandas as pd


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pucks", required=True); ap.add_argument("--table", default="metadata/scp1348_cellxgene.tsv")
    ap.add_argument("--out", default="data/raw/cellxgene_02b01703")
    a = ap.parse_args()
    T = pd.read_csv(a.table, sep="\t", comment="#", dtype=str).set_index("puck")
    want = a.pucks.split(",")
    miss = [p for p in want if p not in T.index]
    if miss:
        sys.exit(f"pucks not in {a.table}: {miss}")
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for p in want:
        r = T.loc[p]; url = r["h5ad_url"]
        if not url.startswith("https://datasets.cellxgene.cziscience.com/"):
            sys.exit(f"{p}: unexpected host in {url}")
        dst = os.path.join(a.out, os.path.basename(url)); size = int(r["h5ad_bytes"])
        if os.path.exists(dst) and os.path.getsize(dst) == size:
            print(f"{p}: present ({size} bytes), not downloaded again")
        else:
            if os.path.exists(dst):
                sys.exit(f"{dst} exists with {os.path.getsize(dst)} bytes != {size}; not overwritten, check by hand")
            tmp = dst + ".part"
            req = urllib.request.Request(url, headers={"User-Agent": "spatial-tcr-atlas/1.0 (research download)"})
            with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as fh:
                while True:
                    b = resp.read(1 << 20)
                    if not b:
                        break
                    fh.write(b)
            if os.path.getsize(tmp) != size:
                sys.exit(f"{p}: got {os.path.getsize(tmp)} bytes, API says {size}; kept as {tmp}")
            os.replace(tmp, dst)
            print(f"{p}: downloaded {size} bytes")
        rows.append(dict(puck=p, dataset_id=r["dataset_id"], dataset_version_id=r["dataset_version_id"], title=r["title"],
                         donor_id=r["donor_id"], url=url, file=dst, bytes=os.path.getsize(dst), sha256=sha256(dst),
                         retrieved=time.strftime("%Y-%m-%dT%H:%M:%S")))
    P = pd.DataFrame(rows)
    pp = os.path.join(a.out, "provenance.tsv")
    if os.path.exists(pp):
        P = pd.concat([pd.read_csv(pp, sep="\t", dtype=str), P.astype(str)]).drop_duplicates(["puck", "sha256"], keep="last")
    P.to_csv(pp, sep="\t", index=False)
    print(f"{len(rows)} files -> {a.out}; provenance {pp}")


if __name__ == "__main__":
    main()
