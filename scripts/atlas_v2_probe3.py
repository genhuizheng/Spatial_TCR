"""Read-only probe: TCR blocks of one manifest per standard run (unlinkable-call counts) + shared genes."""
import json, os, glob
runs = {"GSE328481": "outputs/standard/GSE328481/20261206_233204_stereo_std", "GSE179572": "outputs/standard/GSE179572/20261207_102458_1200156",
        "GSE238071": "outputs/standard/GSE238071/20261207_111706_1200320", "SCP_RCC": "outputs/standard/SCP1348/20261207_143753_1200949",
        "SCP_MEL": "outputs/standard/SCP1348/20261207_160202_1201341"}
def walk(d, pre=""):
    for k, v in d.items():
        if isinstance(v, dict):
            walk(v, pre + k + ".")
        elif not isinstance(v, list) or len(v) < 6:
            print("   ", pre + k, "=", v)
for g, r in runs.items():
    ms = sorted(glob.glob(f"{r}/*/manifest.json"))
    print("==", g, r, len(ms), "sections;", sorted(os.listdir(r))[:12])
    m = json.load(open(ms[0]))
    print("  keys", list(m.keys()))
    for k in m:
        if k in ("tcr", "units", "counts", "linkage", "tcr_calls", "observations", "dropped"):
            walk(m[k] if isinstance(m[k], dict) else {k: m[k]}, k + ".")
    walk({k: v for k, v in m.items() if not isinstance(v, (dict, list))})
