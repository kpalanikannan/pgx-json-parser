#!/usr/bin/env nextflow
/*
 * pgx-json-parser v1.1.0
 * PharmCAT report JSON (+ research_drugs.json) -> normalised Parquet tables
 *   PARSE_BATCH : per batch   -> <table>/bNNNNN.parquet
 *   FINALISE    : all batches -> matrix/  (wide matrix, run_summary, gene_coverage)
 *                                reference/ (deduplicated ref_drugs, ref_guidelines, ref_citations)
 */
nextflow.enable.dsl = 2

def helpMessage() {
    log.info """
    nextflow run main.nf --samplesheet samplesheet.csv --outdir results

    --samplesheet              CSV: sample_id,report_json,research_json  (required)
    --outdir                   [${params.outdir}]
    --batch_size               samples per task [${params.batch_size}]
    --detail                   full | core [${params.detail}]
    --out_format               parquet | csv [${params.out_format}]
    --emit_variants            legacy gene_variants table [${params.emit_variants}]
    --include_drug_phenotypes  add phenotypes found only in 'drugs' [${params.include_drug_phenotypes}]
    --matrix_value             raw | harmonised [${params.matrix_value}]
    --matrix_called_only       matrix uses CALLED phenotypes only [${params.matrix_called_only}]
    """.stripIndent()
}

def resolvePath(String p) {
    (p.contains('://') || p.startsWith('/')) ? file(p) : file("${projectDir}/${p}")
}

def makeBatches(List all, int size) {
    def out = []
    for (int s = 0; s < all.size(); s += size) {
        out << all.subList(s, Math.min(s + size, all.size()))
    }
    return out
}

process PARSE_BATCH {
    tag "${batch_id}"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(batch_id), val(sample_ids), val(n_reports),
          path(reports,   stageAs: 'rep*/*'),
          path(researchs, stageAs: 'res*/*')

    output:
    path "gene_calls/${batch_id}.*",     emit: gene_calls
    path "apoe/${batch_id}.*",           emit: apoe
    path "manifest/${batch_id}.*",       emit: manifest
    path "ref_drugs/${batch_id}.*",      optional: true, emit: ref_drugs
    path "ref_guidelines/${batch_id}.*", optional: true, emit: ref_guidelines
    path "ref_citations/${batch_id}.*",  optional: true, emit: ref_citations
    path "drug_recs/${batch_id}.*",              optional: true
    path "gene_variants/${batch_id}.*",          optional: true
    path "reports/${batch_id}.*",                optional: true
    path "genes/${batch_id}.*",                  optional: true
    path "gene_diplotypes/${batch_id}.*",        optional: true
    path "variants/${batch_id}.*",               optional: true
    path "gene_related_drugs/${batch_id}.*",     optional: true
    path "messages/${batch_id}.*",               optional: true
    path "drug_annotations/${batch_id}.*",       optional: true
    path "annotation_gene_values/${batch_id}.*", optional: true
    path "annotation_diplotypes/${batch_id}.*",  optional: true
    path "research/${batch_id}.*",               optional: true
    path "unmapped_fields/${batch_id}.*",        optional: true

    script:
    def reps = reports   instanceof List ? reports   : [reports]
    def ress = researchs instanceof List ? researchs : [researchs]
    def offset = 0
    def lines = []
    sample_ids.eachWithIndex { sid, i ->
        def mine = reps[offset..<(offset + n_reports[i])].join(';')
        offset += n_reports[i]
        lines << "printf '%s\\t%s\\t%s\\n' '${sid}' '${mine}' '${ress[i]}' >> batch_manifest.tsv"
    }
    def flags = ["--detail ${params.detail}"]
    if (params.emit_variants)           flags << '--emit-variants'
    if (params.include_drug_phenotypes) flags << '--include-drug-phenotypes'
    """
    printf 'sample_id\\treport_json\\tresearch_json\\n' > batch_manifest.tsv
    ${lines.join('\n')}

    parse_pharmcat.py parse --manifest batch_manifest.tsv --batch-id ${batch_id} --outdir . --format ${params.out_format} ${flags.join(' ')}
    """
}

process FINALISE {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path gene_calls,     stageAs: 'gene_calls/*'
    path apoe,           stageAs: 'apoe/*'
    path manifest,       stageAs: 'manifest/*'
    path ref_drugs,      stageAs: 'ref_drugs/*'
    path ref_guidelines, stageAs: 'ref_guidelines/*'
    path ref_citations,  stageAs: 'ref_citations/*'

    output:
    path "matrix/*"
    path "reference/*", optional: true

    script:
    def flags = []
    if (params.include_drug_phenotypes) flags << '--include-drug-phenotypes'
    if (params.matrix_called_only)      flags << '--called-only'
    """
    mkdir -p ref_drugs ref_guidelines ref_citations
    parse_pharmcat.py matrix --gene-calls gene_calls --apoe apoe --manifest manifest --outdir matrix --value ${params.matrix_value} --ref-dirs ref_drugs ref_guidelines ref_citations ${flags.join(' ')}
    """
}

workflow {
    if (params.help) { helpMessage(); exit 0 }
    if (!params.samplesheet) { helpMessage(); error "Missing --samplesheet" }

    def no_file = file("${projectDir}/assets/NO_FILE")
    def bs = params.batch_size as int

    sample_ch = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { r ->
            if (!r.sample_id || !r.report_json)
                error "Samplesheet row missing sample_id/report_json: ${r}"
            def reps = r.report_json.split(';').collect { it.trim() }.findAll { it }.collect { resolvePath(it) }
            def res  = r.research_json ? resolvePath(r.research_json) : no_file
            tuple(r.sample_id, reps, res)
        }

    batch_ch = sample_ch
        .toList()
        .flatMap { all ->
            def result = []
            makeBatches(all, bs).eachWithIndex { batch, i ->
                result << tuple(
                    String.format('b%05d', i + 1),
                    batch.collect { it[0] },
                    batch.collect { it[1].size() },
                    batch.collect { it[1] }.flatten(),
                    batch.collect { it[2] }
                )
            }
            return result
        }

    PARSE_BATCH(batch_ch)

    FINALISE(
        PARSE_BATCH.out.gene_calls.collect(),
        PARSE_BATCH.out.apoe.collect(),
        PARSE_BATCH.out.manifest.collect(),
        PARSE_BATCH.out.ref_drugs.collect().ifEmpty([]),
        PARSE_BATCH.out.ref_guidelines.collect().ifEmpty([]),
        PARSE_BATCH.out.ref_citations.collect().ifEmpty([])
    )
}