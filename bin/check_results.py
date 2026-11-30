#!/usr/bin/env python3
"""
Validate a pgx-json-parser output folder.
  python3 bin/check_results.py test_results                  # local test
  python3 bin/check_results.py results --no-sample-checks    # real Lifebit run
Exit code 1 if any check fails.
"""
import argparse, glob, os, sys
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("results", nargs="?", default="test_results")
ap.add_argument("--no-sample-checks", action="store_true")
a = ap.parse_args()
R = a.results

def read(t):
    f = sorted(glob.glob(os.path.join(R, t, "*.parquet")))
    return pd.concat([pd.read_parquet(x) for x in f], ignore_index=True) if f else pd.DataFrame()

print(f"Folder: {R}\n\n{'table':26s}{'files':>7s}{'rows':>12s}")
for d in sorted(p for p in glob.glob(os.path.join(R, "*")) if os.path.isdir(p)):
    f = glob.glob(os.path.join(d, "*.parquet"))
    rows = sum(len(pd.read_parquet(x)) for x in f)
    print(f"{os.path.basename(d):26s}{len(f):>7d}{rows:>12,d}")

s = os.path.join(R, "matrix", "run_summary.csv")
if os.path.exists(s):
    print("\nrun_summary\n", pd.read_csv(s).to_string(index=False))

m, g, apoe, u = read("manifest"), read("gene_calls"), read("apoe"), read("unmapped_fields")
checks = [
    ("manifest present", len(m) > 0),
    ("no duplicate sample_id", len(m) > 0 and not m.sample_id.duplicated().any()),
    ("no ERROR samples", len(m) > 0 and (m.status != "ERROR").all()),
    ("gene_calls present", len(g) > 0),
    ("one apoe row per sample", len(m) > 0 and len(apoe) == m.sample_id.nunique()),
    ("matrix written", os.path.exists(os.path.join(R, "matrix", "sample_gene_matrix.parquet"))),
    ("no unmapped JSON fields", len(u) == 0),
]
if not a.no_sample_checks and len(g):
    c = g[g.sample_id == "PGP0000015"]
    ph = lambda gn: set(c[(c.gene == gn) & (c.guideline_source == "CPIC")].phenotype)
    checks += [
        ("PGP0000015: 42 gene rows", len(c) == 42),
        ("CYP2C19 = Normal Metabolizer", ph("CYP2C19") == {"Normal Metabolizer"}),
        ("CYP2D6 call_source OUTSIDE", set(c[c.gene == "CYP2D6"].call_source) == {"OUTSIDE"}),
        ("HLA-B 3 phenotypes", len(ph("HLA-B")) == 3),
        ("APOE Heterozygous Present",
         "Heterozygous Present" in set(apoe[apoe.sample_id == "PGP0000015"].apoe_status)),
    ]
    v = read("variants")
    if len(v):
        checks.append(("PGP0000015: 1,105 variant rows", len(v[v.sample_id == "PGP0000015"]) == 1105))
    rc = os.path.join(R, "reference", "ref_citations.parquet")
    if os.path.exists(rc):
        checks.append(("372 citations in reference/", len(pd.read_parquet(rc)) == 372))

print()
fail = 0
for name, ok in checks:
    print(("PASS " if ok else "FAIL ") + name)
    fail += not ok
sys.exit(1 if fail else 0)