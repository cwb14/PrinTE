#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { BURNIN    } from './nf/modules/burnin'
include { EMIT_GRID } from './nf/modules/emit_grid'
include { SIMULATE  } from './nf/modules/simulate'
include { SCORE     } from './nf/modules/score'
include { CONTOUR   } from './nf/modules/contour'

def helpMessage() {
    log.info """
    PrinTE - forward simulation of transposable-element genome evolution

    Usage:
      nextflow run . -profile <conda|docker|singularity>,<local|slurm|awsbatch> [options]

    Modes:
      --mode simulate   one parameter set, burn-in through evolve   (default)
      --mode sweep      scatter over a parameter grid, then score every run
                        against a reference genome in one table

    Starting genome (pick one):
      --fasta, --bed        your own genome and PrinTE-format BED
      --size, --chr_number  build a burn-in instead

    TE library (pick one):
      --te_lib     RepeatMasker-headed FASTA, preprocessed by PrinTE
      --clean_lib  already preprocessed, skips that step

    Sweep also needs:
      --ref_tsv, --ref_fasta   the real genome to score against

    Try it:
      nextflow run . -profile test,conda
    """.stripIndent()
}

workflow SIMULATE_ONE {
    take:
    start
    lib
    ratios

    main:
    combo = channel.of(
        [params.insert_rate, params.delete_rate, params.solo_rate, params.length_bias, 'single']
    )
    SIMULATE(combo.combine(start), lib, ratios)

    emit:
    SIMULATE.out.final_gen
}

workflow SWEEP {
    take:
    start
    lib
    ratios

    main:
    combos = EMIT_GRID()
        .splitCsv(header: true)
        .map { r -> [r.ins, r.'del', r.sr, r.k, r.dirname] }

    SIMULATE(combos.combine(start), lib, ratios)

    // Scoring needs each simulation's LTR-RT table, and dating those is an external
    // annotation step (see docs/ltr-annotation.md). The sweep therefore scores only the
    // simulations whose table is already present, and skips the rest. Annotate, then
    // re-run the same command with -resume to pick up scoring without re-simulating.
    // All annotated runs are scored together, so that a run printe-score cannot score
    // is ranked worst against the others instead of stopping the sweep. They are sorted
    // by name, so SCORE's inputs, and -resume, do not depend on the order runs finish.
    annotated = SIMULATE.out.final_gen
        .map { d, _ins, _del, _sr, _k, fa, _bed, _lib ->
            [d, fa, file("${params.outdir}/simulations/${d}/${params.exp_tsv_name}")]
        }
        .filter { row -> row[2].exists() }
        .collect(flat: false, sort: { a, b -> a[0] <=> b[0] })
        .map { rows -> [rows.collect { r -> r[0] }, rows.collect { r -> r[1] }, rows.collect { r -> r[2] }] }

    SCORE(annotated, file(params.ref_tsv), file(params.ref_fasta))
    CONTOUR(SCORE.out)

    emit:
    SCORE.out
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }

    if (!(params.mode in ['simulate', 'sweep'])) {
        error("--mode must be simulate or sweep, not '${params.mode}'")
    }
    if (!params.clean_lib && !params.te_lib) {
        error("Provide --clean_lib or --te_lib")
    }
    if ((params.fasta && !params.bed) || (params.bed && !params.fasta)) {
        error("--fasta and --bed go together: give both, or neither to build a burn-in")
    }
    lib = file(params.clean_lib ?: params.te_lib)

    // Placeholder files stand in for optional inputs so the process signatures stay
    // fixed; each process checks the name and drops the flag.
    cds    = params.cds    ? file(params.cds)    : file("${projectDir}/assets/NO_CDS")
    ratios = params.ratios ? file(params.ratios) : file("${projectDir}/assets/NO_RATIOS")

    if (params.fasta && params.bed) {
        start = channel.of([file(params.fasta), file(params.bed)])
    } else {
        BURNIN(lib, cds, ratios)
        start = BURNIN.out.start
    }

    if (params.mode == 'sweep') {
        if (!params.ref_tsv || !params.ref_fasta) {
            error("--mode sweep needs --ref_tsv and --ref_fasta to score against. See docs/nextflow.md for the annotation step that comes first.")
        }
        SWEEP(start, lib, ratios)
    } else {
        SIMULATE_ONE(start, lib, ratios)
    }
}
