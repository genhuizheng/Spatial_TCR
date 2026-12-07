#!/usr/bin/env python3
"""Build metadata/specimens.tsv: one row per section (or puck) of every dataset, with the specimen identity taken from the
source metadata, never inferred from clonotype sharing, sample grouping or file names.

Sources (read only):
  GEO SOFT   data/raw/geo_meta/<GSE>_family.soft.gz (Sample_title, Sample_source_name_ch1, Sample_characteristics_ch1)
  sheets     metadata/xenium_all_samples.tsv, gse328481_samples.tsv, gse179572_samples.tsv, gse238071_samples.tsv
             (section -> GSM), metadata/scp1348_samples.tsv (converted pucks)
  CELLxGENE  metadata/scp1348_cellxgene.tsv (author donor_id, disease, tissue, title; collection 02b01703-...)

Columns: dataset, section, accession, author_sample_id, section_or_puck, patient_id (= the value in the standard run's obs
`patient`), patient_id_source, specimen_id, cancer_type, tissue_role, anatomical_site, treatment_status, marker_panel,
metadata_source, evidence, status. A field the source does not give is "not_reported" (explicit, never blank).

Run on TACC from the project root:  python scripts/build_specimens.py  (writes metadata/specimens.tsv)
"""
import gzip
import os
import re

import pandas as pd

NR = "not_reported"


def soft(gse, root="data/raw/geo_meta"):
    out, cur = {}, None
    with gzip.open(os.path.join(root, f"{gse}_family.soft.gz"), "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("^SAMPLE"):
                cur = line.split("=", 1)[1].strip(); out[cur] = {"title": "", "source": "", "ch": {}}
            elif cur and line.startswith("!Sample_title"):
                out[cur]["title"] = line.split("=", 1)[1].strip()
            elif cur and line.startswith("!Sample_source_name_ch1"):
                out[cur]["source"] = line.split("=", 1)[1].strip()
            elif cur and line.startswith("!Sample_characteristics_ch1"):
                kv = line.split("=", 1)[1].strip()
                k, _, v = kv.partition(":")
                out[cur]["ch"][k.strip().lower()] = v.strip()
    return out


def ev(g, m):
    return f"GEO {g}: title '{m['title']}'; source '{m['source']}'; " + "; ".join(f"{k}: {v}" for k, v in m["ch"].items())


def read(p):
    return pd.read_csv(p, sep="\t", comment="#", dtype=str).fillna("")


def main():
    rows = []
    # GSE300147 Xenium HNSCC
    S = soft("GSE300147")
    for _, r in read("metadata/xenium_all_samples.tsv").iterrows():
        m = S[r["gsm"]]; c = m["ch"]
        rec = c.get("recurrence", "")
        rows.append(dict(dataset="GSE300147", section=r["sample"], accession=r["gsm"], author_sample_id=m["title"],
                         section_or_puck=r["sample"], patient_id=r["patient"], patient_id_source=f"GEO Sample_title ({m['title']})",
                         specimen_id=f"GSE300147_P{r['patient']}_{(rec or NR).lower()}", cancer_type="head and neck squamous cell carcinoma",
                         tissue_role={"Primary": "primary tumour", "Recurrent": "recurrent tumour"}.get(rec, NR),
                         anatomical_site=c.get("site of tumor resection", NR) or NR, treatment_status=NR, marker_panel="squamous",
                         metadata_source="GEO SOFT GSE300147", evidence=ev(r["gsm"], m)))
    # GSE328481 Stereo-XCR-seq LUAD
    S = soft("GSE328481")
    for _, r in read("metadata/gse328481_samples.tsv").iterrows():
        m = S[r["gsm"]]
        rows.append(dict(dataset="GSE328481", section=r["sample"], accession=r["gsm"], author_sample_id=m["title"].split(",")[0],
                         section_or_puck=r["chip"], patient_id=r["patient"], patient_id_source=f"GEO Sample_title ({m['title']})",
                         specimen_id=f"{r['patient']}_lung", cancer_type="lung adenocarcinoma", tissue_role=NR,
                         anatomical_site=m["ch"].get("tissue", NR), treatment_status=NR, marker_panel="luad",
                         metadata_source="GEO SOFT GSE328481", evidence=ev(r["gsm"], m)))
    # GSE179572 Visium brain metastases
    S = soft("GSE179572")
    pan = {"lung adenocarcinoma": "luad", "melanoma": "melanoma", "renal cell carcinoma (clear cell)": "rcc", "breast carcinoma": "breast"}
    for _, r in read("metadata/gse179572_samples.tsv").iterrows():
        m = S[r["gsm"]]; pt = m["ch"].get("primary tumor", NR)
        rows.append(dict(dataset="GSE179572", section=r["sample"], accession=r["gsm"], author_sample_id=m["title"],
                         section_or_puck=m["ch"].get("visium gene expression slideserial number", r.get("slide", NR)),
                         patient_id=r["patient"], patient_id_source=f"GEO Sample_title ({m['title']})",
                         specimen_id=f"{r['patient']}_brain_met", cancer_type=f"brain metastasis of {pt}", tissue_role="metastasis",
                         anatomical_site="brain", treatment_status=NR, marker_panel=pan.get(pt, "none"),
                         metadata_source="GEO SOFT GSE179572", evidence=ev(r["gsm"], m)))
    # GSE238071 SPTCR-seq GBM
    S = soft("GSE238071")
    for _, r in read("metadata/gse238071_samples.tsv").iterrows():
        m = S[r["gsm"]]; c = m["ch"]
        rows.append(dict(dataset="GSE238071", section=r["sample"], accession=r["gsm"], author_sample_id=m["title"],
                         section_or_puck=r["dryad_section"], patient_id=r["patient"],
                         patient_id_source=f"GEO Sample_title ({m['title']}) + Dryad section {r['dryad_section']}",
                         specimen_id=f"{r['patient']}_T", cancer_type=f"glioblastoma, {c.get('idh-status', NR)}",
                         tissue_role="primary tumour" if c.get("treatment", "").lower() == "primary" else NR,
                         anatomical_site=f"brain, {c.get('brain region', NR).lower()}",
                         treatment_status=f"GEO 'treatment: {c.get('treatment', NR)}'", marker_panel="glioma",
                         metadata_source="GEO SOFT GSE238071", evidence=ev(r["gsm"], m)))
    # SCP1348 Slide-TCR-seq: identity from the paper's CELLxGENE collection (author donor ids)
    C = read("metadata/scp1348_cellxgene.tsv")
    conv = read("metadata/scp1348_samples.tsv").set_index("puck")
    for _, c in C[C["organism"] == "Homo sapiens"].iterrows():
        if c["disease"] == "normal":
            continue
        t = c["title"]
        mel = c["disease"] == "metastatic melanoma"
        pre = "pre aPD1" in t; post = "post aPD1" in t
        site = c["tissue"]
        pref = "Mel" if mel else "RCC"
        sec = conv.at[c["puck"], "sample"] if c["puck"] in conv.index else f"{pref}_{c['puck']}"
        status = ("converted (SCP1348 expression)" if c["puck"] in conv.index else
                  "pending: expression only on CELLxGENE (download not approved)" if mel else
                  "not converted: no author bead table / TCR only as read-level MiXCR or pickles")
        rows.append(dict(dataset="SCP1348", section=sec, accession=f"CELLxGENE dataset {c['dataset_id']}", author_sample_id=f"Puck_{c['puck']}",
                         section_or_puck=c["puck"], patient_id=c["donor_id"], patient_id_source="CELLxGENE donor_id (author-submitted metadata)",
                         specimen_id=f"{c['donor_id']}_{site.replace(' ', '_')}" + ("_pre_aPD1" if pre else "_post_aPD1" if post else ""),
                         cancer_type="cutaneous melanoma" if mel else "renal cell carcinoma",
                         tissue_role="metastasis" if (mel or site == "lung") else "primary tumour",
                         anatomical_site=("lymph node (axillary, per Liu 2022 STAR Methods)" if mel else site),
                         treatment_status=("before PD-1 inhibitor (Liu 2022 STAR Methods, Sample information)" if mel else
                                           "pre anti-PD-1 (baseline nephrectomy specimen)" if pre else
                                           "post anti-PD-1 + VEGF inhibitor, ~11 months (Liu 2022 STAR Methods)" if post else NR),
                         marker_panel="melanoma" if mel else "rcc",
                         metadata_source="CELLxGENE collection 02b01703-bf1b-48de-b99a-23bef8cccc81 (metadata/scp1348_cellxgene.tsv); "
                                         "Liu et al. 2022 Immunity STAR Methods (PMC9745674); authors' R code groups 200727_08/09/10 "
                                         "post and 200727_12/13 pre (github.com/soph-liu/Slide-TCR-seq)",
                         evidence=f"title '{t}'; disease '{c['disease']}'; tissue '{site}'; donor '{c['donor_id']}'; sex {c['sex']}; "
                                  f"{c['development_stage']}; cell_count {c['cell_count']}", status=status))
    D = pd.DataFrame(rows)
    D["status"] = D["status"].fillna("converted") if "status" in D else "converted"
    for col in D.columns:
        D[col] = D[col].fillna("").replace("", NR)
    hdr = ("# Specimen provenance, one row per section / puck (scripts/build_specimens.py; sources in its docstring).\n"
           "# Required by scripts/check_specimens.py before B1 / B2 and by slidetcr_to_standard.py. Never inferred from TRB sharing.\n")
    with open("metadata/specimens.tsv", "w") as fh:
        fh.write(hdr); D.to_csv(fh, sep="\t", index=False)
    print(D.groupby(["dataset", "cancer_type", "tissue_role", "status"]).size().to_string())


if __name__ == "__main__":
    main()
