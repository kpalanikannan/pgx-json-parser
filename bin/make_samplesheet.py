#!/usr/bin/env python3
"""
Build samplesheet.csv for pgx-json-parser by scanning PGP sample folders.
All PharmCAT JSONs of a sample (PGPxxx*.json, except research_drugs.json)
are listed in report_json separated by ';' - same rule as the notebook.

  python make_samplesheet.py --root ~/session_data/filesystems \
      --sources nextflow nextflow-latest \
      --path-prefix <storage path of --root as seen by pipeline workers> \
      --limit 100 --out samplesheet_100.csv
"""
import argparse, csv, os
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--sources", nargs="+", default=["nextflow", "nextflow-latest"])
ap.add_argument("--prefix", default="PGP")
ap.add_argument("--path-prefix", default=None)
ap.add_argument("--limit", type=int, default=None)
ap.add_argument("--out", default="samplesheet.csv")
a = ap.parse_args()
root = Path(a.root).expanduser()

def remap(p):
    if not p or not a.path_prefix:
        return p
    return a.path_prefix.rstrip("/") + "/" + Path(p).relative_to(root).as_posix()

n = dup = no_report = multi = 0
seen = set()
with open(a.out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sample_id", "report_json", "research_json"])
    for src in a.sources:
        base = root / src / "pipeline" / "pipeline_output"
        if not base.is_dir():
            print(f"skip (not found): {base}")
            continue
        with os.scandir(base) as it:
            for e in it:
                if a.limit and n >= a.limit:
                    break
                if not (e.name.startswith(a.prefix) and e.is_dir(follow_symlinks=False)):
                    continue
                reports, research = [], None
                for f in os.scandir(e.path):
                    if not f.is_file(follow_symlinks=False):
                        continue
                    if f.name == "research_drugs.json":
                        research = f.path
                    elif f.name.startswith(e.name) and f.name.endswith(".json"):
                        reports.append(f.path)
                if not reports:
                    no_report += 1
                    continue
                if e.name in seen:
                    dup += 1
                    continue
                seen.add(e.name)
                multi += len(reports) > 1
                w.writerow([e.name, ";".join(remap(p) for p in sorted(reports)),
                            remap(research) or ""])
                n += 1
print(f"wrote {n} samples to {a.out} | multi-report samples: {multi} | "
      f"folders without report JSON: {no_report} | duplicates across sources skipped: {dup}")
