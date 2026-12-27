#!/usr/bin/env nextflow
/*
 * ultimaC4walker — Nextflow pipeline
 * FASTQ -> (bwa index) -> align + filter + MACS3 peaks + bigWig + QC -> MultiQC
 *
 * Each sample is processed by the same `c4walker` tool that powers the
 * standalone and container paths, so all three run modes execute the same
 * commands — Nextflow just adds per-sample parallelism, resume and reporting.
 *
 * Usage:
 *   nextflow run nextflow/main.nf \
 *     --samplesheet samples.csv \
 *     --fasta genome.fa \
 *     --outdir results \
 *     -profile docker
 *
 * Samplesheet (CSV) columns:
 *   sample,assay,mark,fastq_1,fastq_2[,control]
 * where assay is one of: chipseq | cutrun | cuttag | atac,
 * fastq_2 is empty for single-end data, and the optional control names another
 * sample of the sheet (input or IgG). Controls are processed first.
 */

nextflow.enable.dsl = 2

include { BWA_INDEX                    } from './modules/bwa_index.nf'
include { C4WALKER as C4WALKER_CONTROL } from './modules/c4walker_sample.nf'
include { C4WALKER                     } from './modules/c4walker_sample.nf'
include { MULTIQC                      } from './modules/multiqc.nf'

workflow {

    if (!params.samplesheet) { error "Please provide --samplesheet" }
    if (!params.fasta && !params.bwa_index) { error "Please provide --fasta (or --bwa_index)" }

    blacklist = params.blacklist ? file(params.blacklist, checkIfExists: true)
                                 : file("${projectDir}/assets/NO_BLACKLIST")
    engine_config = params.engine_config ? file(params.engine_config, checkIfExists: true)
                                         : file("${projectDir}/assets/NO_ENGINE_CONFIG")

    // The sheet is read up front, so that control names can be checked before
    // anything runs. Each entry is [meta, reads].
    samples = file(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .collect { row ->
            def paired  = row.fastq_2 && row.fastq_2.trim()
            def control = row.control ? row.control.trim() : ''
            if (control in ['None', 'none', 'NONE', 'NA', '-']) { control = '' }
            def assay = row.assay.toUpperCase()
            if (assay == 'ATAC') { control = '' }            // ATAC peaks never use a control
            def meta = [ id: row.sample, assay: assay, mark: row.mark ?: 'NA',
                         control: control, libtype: paired ? 'PE' : 'SE' ]
            def files = [ file(row.fastq_1, checkIfExists: true) ]
            if (paired) { files << file(row.fastq_2, checkIfExists: true) }
            [ meta, files ]
        }

    ids          = samples.collect { s -> s[0].id }
    control_ids  = samples.collect { s -> s[0].control }.findAll { c -> c }.unique()
    unknown      = control_ids.findAll { c -> !(c in ids) }
    if (unknown) { error "control not in the sample sheet: ${unknown.join(', ')}" }
    nested       = samples.findAll { s -> s[0].id in control_ids && s[0].control }
    if (nested)  { error "a control cannot have a control itself: ${nested.collect { s -> s[0].id }.join(', ')}" }

    // Build the BWA index once, reuse for every sample (unless one is given).
    if (params.bwa_index) {
        index_ch = Channel.fromPath(params.bwa_index, checkIfExists: true, type: 'any').collect()
    } else {
        index_ch = BWA_INDEX(file(params.fasta, checkIfExists: true)).index.collect()
    }

    // Controls first; their filtered BAM is then handed to the samples using it.
    controls = Channel.fromList(samples.findAll { s -> s[0].id in control_ids })
        .map { meta, reads -> tuple(meta, reads, []) }
    C4WALKER_CONTROL(controls, index_ch, blacklist, engine_config)
    control_bam = C4WALKER_CONTROL.out.bam
        .map { meta, files -> tuple(meta.id, files.find { f -> f.name.endsWith('.bam') }) }

    others = Channel.fromList(samples.findAll { s -> !(s[0].id in control_ids) })
    with_control = others
        .filter { meta, reads -> meta.control }
        .map { meta, reads -> tuple(meta.control, meta, reads) }
        .combine(control_bam, by: 0)
        .map { control, meta, reads, bam -> tuple(meta, reads, bam) }
    without_control = others
        .filter { meta, reads -> !meta.control }
        .map { meta, reads -> tuple(meta, reads, []) }
    C4WALKER(with_control.mix(without_control), index_ch, blacklist, engine_config)

    // Aggregate every per-sample QC directory into one MultiQC report.
    MULTIQC(
        C4WALKER.out.qc
            .mix(C4WALKER.out.peaks, C4WALKER_CONTROL.out.qc, C4WALKER_CONTROL.out.peaks)
            .collect()
    )
}

// Note: a custom `workflow.onComplete` handler is intentionally omitted —
// Nextflow's built-in completion summary already reports success/failure and
// the results path, and a top-level handler is rejected by the strict language
// parser in Nextflow 26.x. Results are published under `params.outdir`.
