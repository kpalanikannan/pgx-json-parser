# PGx PharmCAT JSON Parser

**Version: 1.1.0**

Nextflow-based pipeline for converting PharmCAT JSON reports and associated `research_drugs.json` files into structured, analytics-ready **Parquet datasets**.

The pipeline is designed for:

- local development and testing on macOS/Linux;
- execution through **Lifebit Advanced Analytics / Nextflow**;
- downstream analytics with **DuckDB, Python, pandas, SQL and Jupyter**;
- later integration with the read-only OMOP PostgreSQL database without writing PGx results back to OMOP.

---

## 1. Purpose

The original PharmCAT JSON contains nested information covering:

- gene calls;
- diplotypes;
- phenotypes;
- allele functions and activity values;
- variants;
- gene-level messages;
- drug recommendations;
- CPIC and DPWG guideline annotations;
- FDA annotations;
- genotype-specific recommendations;
- related drugs;
- guidelines;
- publications and citations;
- PharmCAT/CPIC/DPWG version information.

`research_drugs.json` additionally provides the APOE result used in this research workflow.

The objective of this pipeline is to preserve these data in **structured Parquet tables** so that the JSON does not need to be repeatedly parsed for routine research analytics.

The original JSON should nevertheless be retained as the **source data**.

---

# 2. Architecture

```text
PharmCAT JSON
       +
research_drugs.json
       |
       v
    Nextflow
       |
       v
parse_pharmcat.py
       |
       +--------------------+
       |                    |
       v                    v
Analytical tables     Detailed JSON tables
       |                    |
       +---------+----------+
                 |
                 v
              Parquet
                 |
          +------+------+
          |             |
          v             v
       DuckDB         Python
          |             |
          +------+------+
                 |
                 v
          Read-only OMOP
          PostgreSQL joins
```

**OMOP PostgreSQL remains read-only.**

The pipeline does not create or modify OMOP tables.

---

# 3. Repository structure

```text
pgx-json-parser/
|
|-- main.nf
|-- nextflow.config
|-- Dockerfile
|-- README.md
|
|-- assets/
|   `-- NO_FILE
|
|-- bin/
|   |-- parse_pharmcat.py
|   |-- make_samplesheet.py
|   `-- pgx_duckdb.py
|
`-- test/
    |-- samplesheet_test.csv
    `-- data/
        `-- test/
            |-- test.phased_subsetted_bam.report.json
            `-- research_drugs.json
```

`bin/parse_pharmcat.py` must be **v1.1.0**.

Verify before running:

```bash
grep -n "V='1.1.0'" bin/parse_pharmcat.py
bin/parse_pharmcat.py parse --help | grep -A3 detail
```

The parser help must show:

```text
--detail {full,core}
```

---

# 4. Pipeline inputs

The recommended input is a CSV samplesheet:

```text
sample_id,report_json,research_json
test,/path/test.phased_subsetted_bam.report.json,/path/research_drugs.json
```

The pipeline converts this into the internal TSV used by the parser.

A sample can have more than one PharmCAT report. Multiple report files are separated by `;`.

Example:

```text
PGP00001,/path/report1.json;/path/report2.json,/path/research_drugs.json
```

If APOE data are unavailable, `research_json` can be blank.

The parser records APOE as:

```text
Not Found
```

rather than dropping the sample.

---

# 5. Parser modes

## Full mode

Recommended for the research dataset:

```text
--detail full
```

This stores both the analysis-ready tables and the detailed content of the JSON.

Full mode is the recommended mode for the production PGx parse because it reduces the need to re-read approximately the full JSON cohort when additional analytical questions emerge.

## Core mode

```text
--detail core
```

Core mode produces only the principal analysis tables:

- `gene_calls`
- `drug_recs`
- `apoe`
- `manifest`

Use this only when storage or processing requirements justify excluding the detailed JSON structures.

---

# 6. Analysis-ready Parquet tables

## `gene_calls`

Primary table for PGx phenotype analytics.

Approximate grain:

```text
sample
× guideline source
× gene
× diplotype
× phenotype
```

Important fields include:

- `sample_id`
- `guideline_source`
- `gene`
- `diplotype`
- `allele1`
- `allele2`
- allele function
- allele activity
- `phenotype`
- `phenotype_harmonised`
- `phenotype_status`
- `activity_score`
- `call_source`
- `phased`
- `effectively_phased`
- undocumented variation indicator
- position counts.

### Phenotype status

The parser preserves the source phenotype and additionally classifies it as:

```text
CALLED
NOT_APPLICABLE
INDETERMINATE
NO_PHENOTYPE
NO_DIPLOTYPE
```

For phenotype frequency analysis, normally use:

```sql
WHERE phenotype_status = 'CALLED'
```

---

## `drug_recs`

Structured patient-level PharmCAT drug recommendations.

Approximate grain:

```text
sample
× annotation source
× drug
× guideline annotation
× gene
```

Includes:

- drug;
- gene;
- phenotype;
- recommendation;
- recommendation classification;
- population;
- implication;
- dosing-information indicator;
- alternate-drug indicator;
- prescribing-guidance indicator.

This table is intended to support later joins to OMOP medication exposures.

---

## `apoe`

One row per sample.

Includes:

- homozygous indicator;
- heterozygous indicator;
- interpreted APOE status;
- research-file availability;
- parse errors.

Example status:

```text
Heterozygous Present
```

---

## `manifest`

Quality-control table.

One row per sample containing:

- parser version;
- PharmCAT version;
- CPIC version;
- DPWG version;
- report file;
- number of reports;
- JSON layout found;
- gene row count;
- drug row count;
- variant row count;
- number of unmapped JSON fields;
- APOE status;
- processing status;
- warnings;
- errors.

Processing status:

```text
OK
WARN
ERROR
```

Always review this table before starting cohort-level analysis.

---

# 7. Detailed JSON Parquet tables

With:

```text
--detail full
```

the pipeline additionally produces the following normalized datasets.

## `reports`

Report provenance:

- title;
- timestamp;
- PharmCAT version;
- CPIC version;
- DPWG version.

---

## `genes`

One row per:

```text
sample × guideline source × gene
```

Includes the gene-level PharmCAT information such as:

- chromosome;
- allele-definition version/source;
- phenotype version/source;
- call source;
- phasing;
- undocumented variation status;
- uncalled haplotypes;
- number of variants;
- number of messages;
- number of diplotypes;
- related-drug counts.

---

## `gene_diplotypes`

Stores the different diplotype structures supplied by PharmCAT.

The `diplotype_type` identifies:

```text
recommendation
source
matcher_component
matcher_homozygous_component
```

This avoids losing the matcher/source diplotypes when a recommendation diplotype is selected for routine analytics.

---

## `variants`

Detailed per-position variant information.

Approximate grain:

```text
sample
× guideline source
× gene
× variant
```

Includes:

- chromosome;
- genomic position;
- rsID;
- genotype call;
- wild-type allele;
- alleles;
- phasing;
- warning information;
- undocumented-variation flag;
- derived no-call indicator;
- derived non-reference indicator.

CPIC and DPWG may contain repeated instances of the same underlying variant call. Do not assume each row represents a unique genomic observation without checking the guideline source.

---

## `gene_related_drugs`

Structured representation of the drugs linked to each gene in the PharmCAT report.

---

## `messages`

Captures PharmCAT messages instead of retaining only a message count.

The `scope` identifies whether the message came from:

```text
report
gene
drug
annotation
```

Fields include:

- rule name;
- rule version;
- exception type;
- full message;
- matched gene;
- matched variant;
- matched drugs;
- matched diplotypes;
- called/missing haplotypes;
- missing variants.

This table is useful for PGx call-quality and exception analysis.

---

## `drug_annotations`

Detailed guideline annotation data including:

- drug;
- annotation source;
- guideline;
- population;
- classification;
- recommendation;
- implications;
- highlighted variants;
- dosing-information flag;
- alternate-drug flag;
- other-prescribing-guidance flag;
- participating genes;
- original phenotype/lookup/activity-score structures.

---

## `annotation_gene_values`

Normalizes annotation-level maps into rows by gene:

```text
annotation
× gene
```

Includes:

- phenotype;
- lookup key;
- activity score.

---

## `annotation_diplotypes`

Preserves the genotype/diplotype structures found inside PharmCAT drug annotations.

---

# 8. Publications, PubMed and citation data

Publication information is retained in the reference datasets.

## `ref_citations`

Stores:

- related drug;
- annotation source;
- citation rank;
- title;
- authors;
- journal;
- year;
- `pmid`;
- `_sameAs` URL as `same_as`;
- CPIC version.

In the supplied PharmCAT test report, the explicit `pmid` field is empty for the citations, while the `same_as` field contains NCBI PMC/PubMed or FDA links.

Therefore:

**Do not assume `pmid IS NULL` means there is no literature reference.**

PubMed identifiers can later be extracted from PubMed URLs, while PMC identifiers should remain distinguished from PubMed IDs.

---

## `ref_guidelines`

Contains reference-level guideline information such as:

- guideline ID;
- guideline name;
- guideline source;
- URL;
- version;
- drug;
- annotation source.

---

## `ref_drugs`

Contains reference-level drug information such as:

- PharmGKB/drug ID;
- drug name;
- source;
- version;
- URLs;
- associated variant structure;
- number of guidelines;
- number of citations.

Reference tables are highly repetitive between patients. The final pipeline step deduplicates them into:

```text
reference/
```

For analytics, use:

```text
reference/ref_drugs.parquet
reference/ref_guidelines.parquet
reference/ref_citations.parquet
```

rather than the intermediate per-batch `ref_*` directories.

---

# 9. `research_drugs.json`

The file is preserved in two ways.

## APOE table

Important APOE fields are normalized into:

```text
apoe/
```

for direct analysis.

## `research`

Full mode additionally flattens `research_drugs.json` into:

```text
sample_id
research_file
json_path
value_type
value
```

This means additional fields added to the research JSON can be queried without requiring a fixed wide schema.

---

# 10. Unknown/future JSON fields

Full mode includes:

```text
unmapped_fields/
```

If the parser encounters a field that it does not explicitly recognize, it stores:

- sample ID;
- source file;
- JSON path;
- value type;
- JSON value.

The sample is also marked with a warning.

This is an important safeguard against silent information loss if a future PharmCAT version adds new fields.

For the current supplied PharmCAT test JSON, validation produced:

```text
unmapped_fields = 0
```

meaning the parser recognized all fields present in that test report.

---

# 11. Wide sample × gene matrix

The final pipeline process generates:

```text
matrix/sample_gene_matrix.parquet
matrix/sample_gene_matrix.csv
```

Columns:

```text
sample_id
APOE
ABCG2
CACNA1S
CFTR
...
```

APOE is positioned first, followed by genes alphabetically.

If guideline sources agree:

```text
Normal Metabolizer
```

If they differ:

```text
CPIC:Normal Metabolizer | DPWG:2.0 (Normal Metabolizer)
```

The matrix is designed for:

- review;
- cohort inspection;
- Excel export;
- simple presentation.

**Do not use the wide matrix as the primary statistical table.**

Use `gene_calls` for phenotype frequencies and statistical analysis.

---

# 12. Test validation

The v1.1.0 parser was tested against the supplied PharmCAT report and APOE test file.

For one PharmCAT sample, the validated outputs included approximately:

```text
gene_calls                  42 rows
drug_recs                  193 rows
variants                 1,105 rows
```

The supplied APOE test file produced:

```text
Heterozygous Present
```

A second test sample without `research_drugs.json` produced:

```text
WARN
APOE = Not Found
```

rather than failing the batch.

A two-batch simulation produced:

```text
samples_total          2
samples_error          0
unmapped_fields_total  0
```

---

# 13. Local macOS execution

## Requirements

- Java;
- Nextflow;
- Python 3;
- pandas;
- pyarrow.

Install Python dependencies if required:

```bash
python3 -m pip install pandas pyarrow
```

Before running, verify the parser:

```bash
grep -n "V='1.1.0'" bin/parse_pharmcat.py

bin/parse_pharmcat.py parse --help |
grep -A3 detail
```

The second command must show:

```text
--detail {full,core}
```

Run:

```bash
nextflow run main.nf \
    -profile test,local
```

After a failed run has been corrected:

```bash
nextflow run main.nf \
    -profile test,local \
    -resume
```

---

# 14. Local output validation

Check the run summary:

```bash
cat test_results/matrix/run_summary.csv
```

List generated Parquet datasets:

```bash
find test_results \
    -name "*.parquet" \
    -print
```

Quick Python inspection:

```bash
python3 -c "import pandas as pd,glob;[(print('\n',f),print(pd.read_parquet(f).head())) for f in glob.glob('test_results/*/*.parquet')]"
```

---

# 15. DuckDB analytics

Install DuckDB:

```bash
python3 -m pip install duckdb
```

Example phenotype query:

```sql
SELECT
    gene,
    phenotype,
    COUNT(DISTINCT sample_id) AS samples
FROM read_parquet(
    'results/gene_calls/*.parquet'
)
WHERE phenotype_status = 'CALLED'
  AND guideline_source = 'CPIC'
GROUP BY gene, phenotype
ORDER BY gene, samples DESC;
```

Example variant query:

```sql
SELECT
    gene,
    rsid,
    call,
    COUNT(DISTINCT sample_id) AS samples
FROM read_parquet(
    'results/variants/*.parquet'
)
WHERE is_non_reference = TRUE
GROUP BY gene, rsid, call
ORDER BY samples DESC;
```

Example citations:

```sql
SELECT DISTINCT
    annotation_source,
    drug,
    title,
    journal,
    year,
    same_as
FROM read_parquet(
    'results/reference/ref_citations.parquet'
)
ORDER BY drug, year;
```

---

# 16. Joining to OMOP

The OMOP PostgreSQL database in the TRE is **read-only**.

Do not attempt to write PGx-derived tables into OMOP.

Recommended model:

```text
Parquet PGx data
       |
       v
    DuckDB
       |
       +------> OMOP query/extract
                    |
                    v
             joined analytics
```

The critical linkage is:

```text
sample_id
   |
   v
person_id
```

Establish and validate the sample-to-OMOP-person mapping before undertaking medication exposure or outcome analysis.

---

# 17. Lifebit Advanced Analytics

The production design is:

```text
Git repository
      |
      v
Lifebit Advanced Analytics
      |
      v
Nextflow master
      |
      +---- worker -> batch -> Parquet
      +---- worker -> batch -> Parquet
      +---- worker -> batch -> Parquet
                         |
                         v
                    FINALISE
```

Do **not** use:

```text
-profile local
```

in Lifebit.

`local` exists only for local Mac/Linux testing.

The Lifebit run should use the Docker container configured in `nextflow.config`.

---

# 18. Docker

The worker image must contain:

- Python;
- pandas;
- pyarrow;
- `parse_pharmcat.py` on PATH.

Example:

```dockerfile
FROM python:3.11-slim

RUN pip install --no-cache-dir \
    pandas==2.2.3 \
    pyarrow==18.1.0

COPY bin/ /usr/local/bin/

RUN chmod +x /usr/local/bin/*.py
```

For Apple Silicon when preparing an x86 Azure image:

```bash
docker build \
    --platform linux/amd64 \
    -t <registry>/pgx-json-parser:1.1.0 \
    .
```

Push the image to the registry accessible by Lifebit workers.

---

# 19. Recommended scale-up

Do not move directly from one test sample to the entire cohort.

Recommended progression:

| Stage | Samples | Purpose |
|---|---:|---|
| Unit | 1–2 | parser correctness |
| Test | 100 | Lifebit/Nextflow validation |
| Pilot | 1,000 | memory/runtime/storage assessment |
| Scale pilot | 10,000 | operational and cost validation |
| Production | full cohort | research dataset |

Monitor:

- parse errors;
- warnings;
- unmapped fields;
- CPU;
- memory;
- worker runtime;
- output size.

The detailed `variants` table will be the largest output. Validate its storage footprint during the 1,000-sample pilot before committing to the full-cohort run.

---

# 20. Data-quality rules

Before analytics:

1. `samples_error` should be investigated.
2. Review `samples_warn`.
3. Review `unmapped_fields_total`.
4. Confirm PharmCAT and CPIC versions.
5. Review `call_source = 'OUTSIDE'`.
6. Distinguish `CALLED`, `NOT_APPLICABLE` and `INDETERMINATE`.
7. Count **distinct samples**, not Parquet rows, for cohort frequencies.
8. Treat multiple diplotypes/phenotypes explicitly.
9. Retain the original JSON for provenance and reprocessing.
10. Keep parser versions separate when regenerating datasets.

Recommended output versioning:

```text
results_v1.1.0/
```

Do not mix v1.0.0 and v1.1.0 Parquet batches in the same directory.

---

# 21. Production principle

The Parquet layer is the **research analytics representation** of the PharmCAT output.

The original PharmCAT JSON remains the **source record**.

The intended workflow is:

```text
JSON
  -> reproducible parser
  -> versioned Parquet
  -> DuckDB / Python analytics
  -> read-only OMOP joins
  -> aggregate research results
```

This maintains traceability while making cohort-scale PGx analysis operationally practical.