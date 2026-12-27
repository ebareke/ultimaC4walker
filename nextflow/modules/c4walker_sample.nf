process C4WALKER {
    label 'process_high'
    tag "${meta.id}"
    publishDir "${params.outdir}", mode: 'copy', saveAs: { name -> name.replaceFirst('^out/', '') }

    input:
    tuple val(meta), path(reads), path(control_bam, stageAs: 'control/*')
    path index_files
    path blacklist
    path engine_config

    output:
    tuple val(meta), path("out/align/${meta.id}/*.filtered*.bam*"), emit: bam
    path "out/peaks/${meta.id}/*",                                  emit: peaks, optional: true
    path "out/bigwig/${meta.id}/*",                                 emit: bigwig, optional: true
    path "out/qc/${meta.id}/**",                                    emit: qc, optional: true

    script:
    // One-row sample sheet + a config that points the tool at the staged
    // reference index and blacklist. The c4walker tool itself does the work,
    // so the standalone and Nextflow paths run the same commands.
    // A single staged file is a Path, not a list: take the library type from meta.
    def files = reads instanceof List ? reads : [ reads ]
    def r1 = files[0]
    def r2 = meta.libtype == 'PE' ? files[1] : '-'
    def control = control_bam ? "${control_bam}" : 'None'
    def bl = blacklist.name != 'NO_BLACKLIST' ? "blacklist_bed: ${blacklist}" : ''
    def extra = engine_config.name != 'NO_ENGINE_CONFIG' ? "cat '${engine_config}'; echo" : 'true'
    // Build samples.tsv and config.yaml with printf (no heredoc) so the
    // generated bash is indentation-safe inside the Nextflow script block.
    """
    bwt=\$(find -L . -maxdepth 2 -name '*.bwt' | head -n 1)
    [ -n "\$bwt" ] || { echo "no BWA index (*.bwt) among the staged files" >&2; exit 1; }

    {
      printf 'SAMPLE_ID\\tFASTQ1\\tFASTQ2\\tASSAY\\tMARK\\tCONTROL_ID\\tLIBTYPE\\n'
      printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
        '${meta.id}' '${r1}' '${r2}' '${meta.assay}' '${meta.mark}' '${control}' '${meta.libtype}'
    } > samples.tsv

    # Keys set below take precedence over the same keys in --engine_config.
    {
      ${extra}
      printf 'project_name: %s\\n' '${params.project}'
      printf 'outdir: out\\n'
      printf 'run_mode: local\\n'
      printf 'threads: %s\\n' '${task.cpus}'
      printf 'bwa_index: %s\\n' "\${bwt%.bwt}"
      printf 'genome_size: %s\\n' '${params.genome_size}'
      printf 'mito_chr: %s\\n' '${params.mito_chr}'
      printf 'min_mapq: %s\\n' '${params.min_mapq}'
      printf 'remove_duplicates: %s\\n' '${params.remove_duplicates}'
      printf '%s\\n' '${bl}'
    } > config.yaml

    c4walker run --run-single '${meta.id}' -c config.yaml -s samples.tsv
    """

    stub:
    """
    mkdir -p out/align/${meta.id} out/peaks/${meta.id} out/bigwig/${meta.id} out/qc/${meta.id}
    touch out/align/${meta.id}/${meta.id}.filtered.nodup.bam
    touch out/align/${meta.id}/${meta.id}.filtered.nodup.bam.bai
    touch out/peaks/${meta.id}/${meta.id}_peaks.narrowPeak
    touch out/bigwig/${meta.id}/${meta.id}.RPKM.bw
    touch out/qc/${meta.id}/${meta.id}.flagstat.txt
    """
}
