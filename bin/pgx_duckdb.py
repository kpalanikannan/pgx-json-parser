#!/usr/bin/env python3
"""
Open all pgx-json-parser outputs as DuckDB views (no data copied).

  python3 bin/pgx_duckdb.py --results test_results            # list tables + row counts
  python3 bin/pgx_duckdb.py --results results --db pgx.duckdb # persistent view catalogue

In Python / Jupyter:
  import sys; sys.path.insert(0, "bin")
  from pgx_duckdb import connect
  con = connect("test_results")
  con.sql("SELECT gene, phenotype, COUNT(*) n FROM gene_calls GROUP BY ALL").df()
"""
import argparse
import glob
import os

import duckdb


def _tables(con):
    return {r[0] for r in con.execute("SHOW TABLES").fetchall()}


def connect(results, db=":memory:"):
    con = duckdb.connect(db)

    # one view per per-batch table folder: <results>/<table>/*.parquet
    for d in sorted(glob.glob(os.path.join(results, "*"))):
        name = os.path.basename(d)
        if not os.path.isdir(d) or name in ("matrix", "reference"):
            continue
        if name.startswith("ref_"):
            continue  # intermediate per-batch copies; use reference/ instead
        if glob.glob(os.path.join(d, "*.parquet")):
            con.execute(
                f"CREATE OR REPLACE VIEW {name} AS "
                f"SELECT * FROM read_parquet('{d}/*.parquet', union_by_name=true)"
            )

    # deduplicated reference catalogue
    for f in sorted(glob.glob(os.path.join(results, "reference", "*.parquet"))):
        name = os.path.basename(f)[:-len(".parquet")]
        con.execute(f"CREATE OR REPLACE VIEW {name} AS SELECT * FROM read_parquet('{f}')")

    # wide matrix
    m = os.path.join(results, "matrix", "sample_gene_matrix.parquet")
    if os.path.exists(m):
        con.execute(f"CREATE OR REPLACE VIEW sample_gene_matrix AS SELECT * FROM read_parquet('{m}')")

    tables = _tables(con)

    # one row per sample x gene x position (CPIC and DPWG repeat the same calls)
    if "variants" in tables:
        con.execute("""
            CREATE OR REPLACE VIEW variants_unique AS
            SELECT * EXCLUDE (guideline_source, report_file) FROM variants
            QUALIFY row_number() OVER (
                PARTITION BY sample_id, gene, chromosome, position, variant_type
                ORDER BY guideline_source) = 1
        """)

    # citations with identifiers parsed from the link (JSON 'pmid' is often empty)
    if "ref_citations" in tables:
        con.execute(r"""
            CREATE OR REPLACE VIEW citations AS
            SELECT *,
              COALESCE(pmid, NULLIF(regexp_extract(same_as, 'pubmed/(\d+)', 1), '')) AS pmid_resolved,
              NULLIF(regexp_extract(same_as, 'pmc/articles/(PMC\d+)', 1), '')         AS pmcid,
              CASE WHEN same_as ILIKE '%fda.gov%'          THEN 'FDA'
                   WHEN same_as ILIKE '%ncbi.nlm.nih.gov%' THEN 'NCBI'
                   WHEN same_as IS NULL                    THEN NULL
                   ELSE 'OTHER' END                                               AS link_type,
              NULLIF(year, -1)                                                    AS year_clean
            FROM ref_citations
        """)
    return con


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    ap.add_argument("--db", default=":memory:")
    a = ap.parse_args()
    if not os.path.isdir(a.results):
        raise SystemExit(f"Folder not found: {a.results}")
    con = connect(a.results, a.db)
    for t in sorted(_tables(con)):
        n = con.execute(f"SELECT COUNT(*) FROM {t}").fetchall()[0][0]
        print(f"{t:28s} {n:>12,}")