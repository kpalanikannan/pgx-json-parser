# Data dictionary - pgx-json-parser v1.0.0

Origin key: **JSON** = copied from the PharmCAT/research JSON unchanged ·
**COUNT** = counted from the JSON · **RULE** = documented derivation (raw value kept)

## gene_calls
| Column | Origin | Meaning |
|---|---|---|
| sample_id | samplesheet | PGP folder name |
| report_file, layout | parser | source file; JSON layout found (source_grouped / ungrouped / nested / list) |
| guideline_source | JSON | genes.<SOURCE> key (CPIC, DPWG); phenotypeSource or UNSPECIFIED if ungrouped |
| gene, chromosome, call_source, phased, effectively_phased, has_undocumented_variations | JSON | gene object fields |
| uncalled_haplotypes, message_types | JSON | ';'-joined |
| n_messages, n_positions | COUNT | messages[], variants[] |
| n_positions_no_call | COUNT | variants with empty / '.' call |
| n_positions_non_reference | COUNT | call allele differs from wildtypeAllele |
| diplotype_origin | RULE | recommendationDiplotypes; sourceDiplotypes only if the former has no phenotype; gene_object; drugs_section (opt-in) |
| diplotype_rank, n_diplotypes | COUNT | position / number of diplotypes (>1 = ambiguous call) |
| diplotype, allele1/2, allele1/2_function, allele1/2_activity | JSON | label, allele name, function, activityValue |
| phenotype | JSON | one row per phenotype (HLA-A/B give several) |
| phenotype_harmonised | RULE | strips a leading score only: "2.0 (Normal Metabolizer)" -> "Normal Metabolizer" |
| phenotype_status | RULE | CALLED / NOT_APPLICABLE (n/a) / INDETERMINATE (Indeterminate, Unknown, No Result) / NO_PHENOTYPE / NO_DIPLOTYPE |
| activity_score, phenotype_data_source, inferred, combination, outside_phenotype | JSON | diplotype fields |

## drug_recs
One row per sample x annotation source x drug x guideline annotation x gene.
All columns JSON except annotation_index (COUNT). A drug annotation that lists
several genes produces one row per gene with the same recommendation.

## apoe
apoe_homozygous / apoe_heterozygous: JSON. apoe_status: RULE (notebook rules):
both true -> Homozygous and Heterozygous Present; hom -> Homozygous Present;
het -> Heterozygous Present; both false -> Not Present; missing/null -> Not Found;
unreadable -> Parse Error.

## manifest
status: ERROR (file missing/unreadable) > WARN (any warning) > OK.
n_genes_with_phenotype counts genes with at least one CALLED phenotype.

## matrix/sample_gene_matrix
APOE first, genes alphabetical. Cell = the phenotype if all sources agree,
otherwise `SOURCE:value | SOURCE:value`. Excludes drugs_section rows unless
`--include_drug_phenotypes`. `--matrix_value harmonised` uses phenotype_harmonised;
`--matrix_called_only` drops n/a and other non-CALLED values. Use for viewing
and export; use gene_calls for analytics.
