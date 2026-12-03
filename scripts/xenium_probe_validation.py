#!/usr/bin/env python3
"""Reproduce McCord et al. 2026 Xenium TCR probe validation (Fig. S10) on all GSE300147 sections.

Their rule (Fig. S10 legend): "For each probe, TCR frequency across gene expression clusters was
normalized to the maximum value for that probe, yielding relative enrichment values from 0 to 1";
probes were selected with "count > 5 and relative enrichment = 1" (i.e. the T cell cluster has the
highest detection frequency), giving "61 TCR probes expressed in over 2,000 T cells in eight
patients". Panel E has one point per probe per patient, so the sections of a patient are pooled;
panel M reports success per run.

Here: clusters are the shared joint clusters (xenium_cluster_all.py) with hand labels; clusters with
the same label are merged (one "T" group, as in their single T cell cluster); label "exclude" drops a
cluster's cells (e.g. low-count debris) from every frequency. For every patient and
every TCR probe on its panel(s): frequency per label = probe-positive cells (count >= 1) / cells of
that label; relative enrichment (RE) = frequency in "T" / maximum frequency over labels; count =
probe-positive cells; fold = T frequency / non-T frequency (panel F). Matched probes are the
patient's own probe group, mismatched probes the other groups on the panel. Selected = matched,
count > 5 and RE = 1 (also reported: >= 5 T cells instead of count > 5). T cells with a selected
probe are counted per section. --targets compares with metadata/mccord2026_figS10_targets.tsv.
Outputs in --out: probe_table.tsv, patient_summary.tsv, run_summary.tsv, summary.json.
"""
import argparse
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_shells import PROBE_RE, read_10x_h5, read_parquet  # noqa: E402


def tsv(path):
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    cols = lines[0].rstrip("\n").split("\t")
    return [dict(zip(cols, l.rstrip("\n").split("\t"))) for l in lines[1:] if l.strip()]


def own_group(prefix, names):
    suffix = os.path.basename(prefix).split("_")[-1]
    groups = {m.group(1) for n in names for m in [PROBE_RE.match(n)] if m}
    cand = sorted((g for g in groups if suffix.startswith(g)), key=len, reverse=True)
    return (cand[0] if cand else None), groups


def stats(cnt, size, labels):
    """cnt, size: dict label -> probe-positive cells, cells. Returns count, T count, RE, fold."""
    freq = {l: cnt.get(l, 0) / size[l] for l in labels if size.get(l)}
    mx = max(freq.values()) if freq else 0
    fT = freq.get("T", 0.0)
    nonT_c = sum(cnt.get(l, 0) for l in labels if l != "T")
    nonT_s = sum(size.get(l, 0) for l in labels if l != "T")
    fN = nonT_c / nonT_s if nonT_s else 0.0
    return (sum(cnt.values()), cnt.get("T", 0), (fT / mx) if mx > 0 else float("nan"),
            (fT / fN) if fN > 0 else (float("inf") if fT > 0 else float("nan")))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--clusters", required=True, help="clusters.tsv from xenium_cluster_all.py")
    ap.add_argument("--labels", required=True, help="cluster<TAB>label, checked by hand; the T cell cluster(s) = T")
    ap.add_argument("--targets", default=None, help="metadata/mccord2026_figS10_targets.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--calls-out", default=None,
                    help="write per-section TCR calls for xenium_shells.py --calls into <dir>/<sample>/calls/ (rule >= 5 T cells)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    sheet = tsv(args.sheet)
    labels = {r["cluster"]: r["label"] for r in tsv(args.labels)}
    clus = defaultdict(dict)
    with open(args.clusters) as fh:
        fh.readline()
        for l in fh:
            s, c, k = l.rstrip("\n").split("\t")
            lab_ = labels.get(k, "unlabelled")
            if lab_ != "exclude":
                clus[s][c] = lab_
    if "T" not in set(labels.values()):
        sys.exit("no cluster labelled T in --labels")

    # per section: probe-positive cells per label, cells per label, T cells per probe
    sec = {}
    group_patient = {}
    for r in sheet:
        pre = os.path.join(args.raw, r["prefix"])
        X, bc, feats = read_10x_h5(pre + "_cell_feature_matrix.h5")
        keep = set(read_parquet(pre + "_cells.parquet.gz").column("cell_id").to_pylist())
        g, groups = own_group(pre, feats["name"])
        if g:
            group_patient[g] = r["patient"]
        lab = np.array([clus[r["sample"]].get(b, "") if b in keep else "" for b in bc], dtype=object)
        ok = lab != ""
        Xc = X.tocsc()
        size = {l: int((lab == l).sum()) for l in set(lab[ok])}
        probes = {}
        for k, n in enumerate(feats["name"]):
            m = PROBE_RE.match(n)
            if not m or feats["feature_type"][k] != "Gene Expression":
                continue
            col = Xc[:, k]
            rows, vals = col.indices, col.data
            keep_ = ok[rows]
            rows, vals = rows[keep_], vals[keep_]
            cnt = defaultdict(int)
            for l in lab[rows]:
                cnt[l] += 1
            probes[n] = dict(group=m.group(1), chain=m.group(3), cdr3=m.group(2), cnt=dict(cnt), cells=set(rows.tolist()),
                             counts=dict(zip(rows.tolist(), vals.tolist())))
        sec[r["sample"]] = dict(row=r, group=g, size=size, probes=probes, isT=(lab == "T"), bc=bc, lab=lab)
        print(f"{r['sample']}: own group {g}; {int(ok.sum())} labelled cells, T {size.get('T', 0)}; "
              f"{len(probes)} TCR probes on the panel (groups {', '.join(sorted(groups))})")

    all_labels = sorted({l for s in sec.values() for l in s["size"]})
    pts = sorted({s["row"]["patient"] for s in sec.values()}, key=int)
    table, sel_by_patient = [], {}
    for p in pts:
        ss = [s for s in sec.values() if s["row"]["patient"] == p]
        g = ss[0]["group"]
        size = defaultdict(int)
        for s in ss:
            for l, v in s["size"].items():
                size[l] += v
        names = sorted({n for s in ss for n in s["probes"]})
        sel = set()
        for n in names:
            cnt = defaultdict(int)
            grp = chain = None
            for s in ss:
                if n in s["probes"]:
                    grp, chain = s["probes"][n]["group"], s["probes"][n]["chain"]
                    for l, v in s["probes"][n]["cnt"].items():
                        cnt[l] += v
            count, cT, re_, fold = stats(cnt, size, all_labels)
            matched = grp == g
            selected = matched and count > 5 and re_ == 1.0
            if selected:
                sel.add(n)
            table.append(dict(patient=p, probe=n, chain=chain, kind="matched" if matched else "mismatched",
                              owner_patient=group_patient.get(grp, ""), count=count, T_count=cT,
                              relative_enrichment=re_, T_vs_nonT_fold=fold, selected="yes" if selected else "no",
                              selected_ge5_T="yes" if (matched and cT >= 5 and re_ == 1.0) else "no"))
        sel_by_patient[p] = sel
    with open(os.path.join(args.out, "probe_table.tsv"), "w") as fh:
        cols = list(table[0])
        fh.write("\t".join(cols) + "\n")
        for t in table:
            fh.write("\t".join(f"{t[c]:.4g}" if isinstance(t[c], float) else str(t[c]) for c in cols) + "\n")

    tg ={r["patient"]: r for r in tsv(args.targets)} if args.targets else {}
    print("\n== per patient (pooled sections): here vs published Fig. S10E")
    print("   patient  matched  RE=1 (paper)   selected: count>5  >=5T | mismatched  RE=1 (paper)")
    psum = []
    for p in pts:
        # only detected probes have a defined relative enrichment (a plotted point in Fig. S10E)
        m = [t for t in table if t["patient"] == p and t["kind"] == "matched" and t["count"] > 0]
        mm = [t for t in table if t["patient"] == p and t["kind"] == "mismatched" and t["count"] > 0]
        re1 = sum(t["relative_enrichment"] == 1.0 for t in m)
        mre1 = sum(t["relative_enrichment"] == 1.0 for t in mm)
        t_ = tg.get(p, {})
        psum.append(dict(patient=p, matched=len(m), matched_RE1=re1, selected=len(sel_by_patient[p]),
                         selected_ge5T=sum(t["selected_ge5_T"] == "yes" for t in m), mismatched=len(mm),
                         mismatched_RE1=mre1, paper_matched=t_.get("matched_probes", ""),
                         paper_matched_RE1=t_.get("matched_RE1", ""), paper_mismatched=t_.get("mismatched_probes", ""),
                         paper_mismatched_RE1=t_.get("mismatched_RE1", "")))
        q = psum[-1]
        print(f"   {p:>7}  {q['matched']:3d} ({q['paper_matched'] or '-':>2})  {re1:3d} ({q['paper_matched_RE1'] or '-':>2})"
              f"        {q['selected']:3d}  {q['selected_ge5T']:4d} | {len(mm):4d} ({q['paper_mismatched'] or '-':>2})"
              f"  {mre1:3d} ({q['paper_mismatched_RE1'] or '-':>2})")
    with open(os.path.join(args.out, "patient_summary.tsv"), "w") as fh:
        cols = list(psum[0])
        fh.write("\t".join(cols) + "\n")
        for q in psum:
            fh.write("\t".join(str(q[c]) for c in cols) + "\n")

    # Two readings of the size criterion: the main text says "detected in at least five T cells",
    # the Fig. S10G legend "count > 5". Both are reported; totals use the patients in --targets.
    rules = {"ge5_T": ("selected_ge5_T", lambda count, cT: cT >= 5, 'main text: "detected in at least five T cells"'),
             "count_gt5": ("selected", lambda count, cT: count > 5, 'Fig. S10G legend: "count > 5"')}
    focus = set(tg) if tg else set(pts)
    out = {}
    for rule, (col, size_ok, desc) in rules.items():
        sel_p = {p: {t["probe"] for t in table if t["patient"] == p and t[col] == "yes"} for p in pts}
        runs = []
        for s_ in sec.values():
            p = s_["row"]["patient"]
            cells = set()
            for n in sel_p[p]:
                if n in s_["probes"]:
                    cells |= {c for c in s_["probes"][n]["cells"] if s_["isT"][c]}
            own = {n: v for n, v in s_["probes"].items() if v["group"] == s_["group"]}
            run_sel = set()
            for n, v in own.items():
                count, cT, re_, fold = stats(v["cnt"], s_["size"], all_labels)
                if size_ok(count, cT) and re_ == 1.0:
                    run_sel.add(n)
            runs.append(dict(sample=s_["row"]["sample"], patient=p, run=s_["row"]["run"], T_cells=s_["size"].get("T", 0),
                             T_cells_with_selected_probe=len(cells), own_probes=len(own),
                             own_selected_in_run=len(run_sel), run_selected=sorted(run_sel)))
        with open(os.path.join(args.out, f"run_summary_{rule}.tsv"), "w") as fh:
            cols = [c for c in runs[0] if c != "run_selected"]
            fh.write("\t".join(cols) + "\n")
            for r in runs:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"\n######## rule {rule} ({desc}) and relative enrichment = 1")
        by_p = defaultdict(list)
        for r in runs:
            by_p[r["patient"]].append(r)
            print(f"   {r['sample']:<10} T cells {r['T_cells']:6d}  own probes {r['own_probes']:3d}  selected in run "
                  f"{r['own_selected_in_run']:3d}  T cells with a patient-selected probe {r['T_cells_with_selected_probe']:5d}")
        m_rows = []
        for p, rr in by_p.items():
            if len(rr) < 2 or p not in focus:
                continue
            a, b = (set(x["run_selected"]) for x in sorted(rr, key=lambda x: x["run"])[:2])
            u = a | b
            if u:
                m_rows.append((p, 100 * len(a & b) / len(u), 100 * len(a - b) / len(u), 100 * len(b - a) / len(u)))
        print("   panel M (both / run 1 only / run 2 only, %):")
        for p, x, y, z in m_rows:
            print(f"     patient {p:>3}: {x:5.1f} / {y:5.1f} / {z:5.1f}")
        print("     paper (patients not named): 61.5/30.8/7.7, 35.7/21.4/42.9, 76.5/11.8/11.8, 71.4/14.3/14.3, 50/20/30, 66.7/0/33.3")
        fp = [p for p in pts if p in focus]
        n_sel = sum(len(sel_p[p]) for p in fp)
        t_cells = sum(r["T_cells_with_selected_probe"] for r in runs if r["patient"] in focus)
        pats = [p for p in fp if sel_p[p]]
        dup = [p for p in fp if len(by_p[p]) >= 2]
        dup_ok = [p for p in dup if all(x["own_selected_in_run"] > 0 for x in by_p[p])]
        print(f"== totals over patients {', '.join(fp)}: here vs paper")
        print(f"   matched probes detected:        {sum(q['matched'] for q in psum if q['patient'] in focus)} (paper 173 plotted)")
        print(f"   matched probes with RE = 1:      {sum(q['matched_RE1'] for q in psum if q['patient'] in focus)} (paper 88)")
        print(f"   selected probes:                 {n_sel} (paper 61)")
        print(f"   T cells with a selected probe:   {t_cells} (paper > 2,000), summed over sections")
        print(f"   patients with a selected probe:  {len(pats)} (paper 8): {', '.join(pats)}")
        print(f"   duplicate patients with a selected probe in both runs: {len(dup_ok)} of {len(dup)} (paper 6 of 7): "
              f"{', '.join(dup_ok)}")
        out[rule] = dict(selected=n_sel, t_cells=t_cells, patients=pats, duplicate_ok=dup_ok, duplicates=dup,
                         panel_m=m_rows)
    json.dump(dict(rules=out, focus_patients=sorted(focus, key=int), labels=labels, group_patient=group_patient),
              open(os.path.join(args.out, "summary.json"), "w"), indent=1)

    if args.calls_out:
        # TCR calls for the shells, McCord main-text rule: a probe is valid for a patient if it is
        # detected in >= 5 T-cluster cells and its relative enrichment in T is 1 (sections pooled).
        # tier_mccord = T-cluster cell with >= 1 count of a valid own probe; tier_strict = the same,
        # counting only probes that also pass the rule within this run.
        ptab = {(t["patient"], t["probe"]): t for t in table}
        n_written = 0
        for s_ in sec.values():
            p, smp = s_["row"]["patient"], s_["row"]["sample"]
            d = os.path.join(args.calls_out, smp, "calls")
            os.makedirs(d, exist_ok=True)
            valid, in_run = set(), set()
            prow = []
            for n, v in sorted(s_["probes"].items()):
                own = v["group"] == s_["group"]
                t = ptab.get((p, n), {})
                count, cT, re_, fold = stats(v["cnt"], s_["size"], all_labels)
                ok_p = own and t.get("selected_ge5_T") == "yes"
                ok_r = own and cT >= 5 and re_ == 1.0
                if ok_p:
                    valid.add(n)
                    if ok_r:
                        in_run.add(n)
                prow.append([n, "tcr_own" if own else "tcr_other", v["chain"], v["cdr3"], v["group"], count, cT,
                             re_, t.get("relative_enrichment", float("nan")), "yes" if ok_p else "no",
                             "yes" if ok_r else "no", "yes" if (ok_p and ok_r) else "no"])
            with open(os.path.join(d, "probe_calls.tsv"), "w") as fh:
                fh.write("probe\tclass\tchain\tcdr3_aa\tprobe_group\tn_cells\tn_T_cells\trun_relative_enrichment\t"
                         "patient_relative_enrichment\tmccord_pass\tpasses_in_run\tstrict_pass\n")
                for r_ in prow:
                    fh.write("\t".join(f"{x:.4g}" if isinstance(x, float) else str(x) for x in r_) + "\n")
            cells = sorted({c for v in s_["probes"].values() for c in v["cells"]})
            nm = ns = 0
            with open(os.path.join(d, "cell_calls.tsv"), "w") as fh:
                fh.write("cell_id\tlabel\town_mccord_probes\town_strict_probes\tother_patient_probes\ttier_mccord\ttier_strict\n")
                for c in cells:
                    pm = [f"{n}:{s_['probes'][n]['counts'][c]}" for n in sorted(valid) if c in s_["probes"][n]["cells"]]
                    ps = [x for x in pm if x.split(":")[0] in in_run]
                    po = [f"{n}:{v['counts'][c]}" for n, v in sorted(s_["probes"].items())
                          if v["group"] != s_["group"] and c in v["cells"]]
                    tm = "yes" if (s_["isT"][c] and pm) else "no"
                    ts = "yes" if (s_["isT"][c] and ps) else "no"
                    nm += tm == "yes"; ns += ts == "yes"
                    fh.write("\t".join([s_["bc"][c], s_["lab"][c], ";".join(pm), ";".join(ps), ";".join(po), tm, ts]) + "\n")
            json.dump(dict(sample=smp, patient=p, probe_group=s_["group"], rule="ge5_T and RE = 1, patient pooled",
                           valid_probes=sorted(valid), strict_probes=sorted(in_run), tier_mccord=nm, tier_strict=ns,
                           labels=args.labels, clusters=args.clusters), open(os.path.join(d, "calls_config.json"), "w"), indent=1)
            n_written += 1
            print(f"calls {smp:<10} valid own probes {len(valid):3d} (also in run {len(in_run):3d}); "
                  f"focal T cells tier_mccord {nm:5d}, tier_strict {ns:5d}")
        print(f"calls for {n_written} sections -> {args.calls_out}")


if __name__ == "__main__":
    main()
