process SIMULATE {
    label 'process_high'
    tag "${dirname}"
    publishDir path: { "${params.outdir}/simulations/${dirname}" }, mode: 'copy'

    input:
    tuple val(ins), val(del), val(sr), val(k), val(dirname), path(fasta), path(bed)
    path lib
    path ratios

    output:
    tuple val(dirname), val(ins), val(del), val(sr), val(k),
          path("gen${params.generation_end}_final.fasta"),
          path("gen${params.generation_end}_final.bed"),
          path("gen${params.generation_end}_final.lib"), emit: final_gen
    path 'pipeline.log'
    path 'pipeline.report', optional: true
    // Every sampled generation, and what --postproc adds: plots, stat tables, and each
    // dated generation's LTR-RT sequences and ages.
    path 'gen*_final.*', optional: true
    path '*.pdf', optional: true
    path 'stat_*.tsv', optional: true
    path '*_LTR.*', optional: true

    script:
    def libflag = params.clean_lib ? "-cl ${lib}" : "-i ${lib}"
    def ratflag = ratios.name != 'NO_RATIOS' ? "-r ${ratios}" : ''
    def post    = params.postproc ? '--postproc' : '--no_postproc'
    // A sweep runs as printe-grid does: rates per bp per generation (-F), and library
    // LTR-RTs without a detectable LTR dropped (--ex_LTR), so a run folder's name means
    // the same from either.
    def rates   = params.mode == 'sweep' ? "-F ${ins},${del} --ex_LTR" : "-ir ${ins} -dr ${del}"
    """
    printe \\
        -f ${fasta} -b ${bed} \\
        ${libflag} ${ratflag} \\
        ${rates} -sr ${sr} -k ${k} \\
        -ge ${params.generation_end} -st ${params.step} \\
        -m ${params.mutation_rate} -TsTv ${params.tstv} \\
        -t ${task.cpus} -s ${params.seed} ${post}
    """
}
