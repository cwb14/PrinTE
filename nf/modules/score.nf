process SCORE {
    label 'process_medium'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(runs), path(genomes, stageAs: 'genome?/*'), path(tables, stageAs: 'table?/*')
    path ref_tsv
    path ref_fasta

    output:
    path 'composite_matrix.tsv'

    // One printe-score (printe.grid.build_composite_matrix) over every annotated run, as
    // for a grid run outside Nextflow: a row per run, with the parameters read from the
    // run folder's name, and a worst-fit row, its reason in the log, for a run it cannot
    // score. Each run's genome and table are staged in genome<i>/ and table<i>/, in the
    // order of `runs`, and linked into a folder named after the run. Staging keeps only
    // the table's file name, so an --exp_tsv_name with a folder in it works too.
    script:
    def genome = "gen${params.generation_end}_final.fasta"
    def table  = params.exp_tsv_name.toString().tokenize('/').last()
    """
    i=0
    for run in ${runs.join(' ')}; do
        i=\$((i + 1))
        mkdir "\$run"
        ln -s "../genome\$i/${genome}" "\$run/${genome}"
        ln -s "../table\$i/${table}" "\$run/${table}"
    done
    python -m printe.grid.build_composite_matrix \\
        --ref-tsv ${ref_tsv} --ref-fasta ${ref_fasta} \\
        --pattern 'insertion_rates_*' --gen-prefix ${genome} \\
        --exp-tsv-name ${table} \\
        --dist-metric ${params.dist_metric} \\
        --pdist-col ${params.pdist_col} \\
        --alphas ${params.alphas} \\
        --threads ${task.cpus} --output composite_matrix.tsv
    """
}
