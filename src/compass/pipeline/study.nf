#!/usr/bin/env nextflow
/*
 * study.nf -- `compass study run`: benchmark tests on paired bulk + single-cell data
 *
 * The CLI resolves study.yml, the dataset YAMLs and execution.yml into one
 * JSON file (params.study). Stages:
 *
 *   PREPARE   per dataset: a plain-file bundle (counts.mtx.gz, genes, cells,
 *             meta.tsv, bulk/<kind>.tsv, bulk_samples.tsv, truth/) + units.txt
 *   UNIT      per test x held-out unit (heldout_deconv, generative)
 *   DERIVE    per test over another test's estimates (calibration, known_truth)
 *   UNIT2     per test x unit, reading a DERIVE output (sampling)
 *   SCORE     per unit-level test: collect, score, paired tests, test.json
 *   FIGURES   per test x benchmark figure script (scripts/figures/), reading only
 *             the published scores; its own code hash, so editing a figure
 *             reruns only that figure (`compass study figures` redraws without Nextflow)
 *
 * Every task gets its settings as a JSON value plus a hash of the code it
 * runs, so -resume reruns a task only when its settings, inputs or code change.
 * Resources, Slurm options and the container come per task from the JSON
 * (execution.yml); nothing is read from environment variables.
 */
// the resolved study (strict syntax allows no top-level variables; the file is small)
def study() { new groovy.json.JsonSlurper().parse(file(params.study)) }
def J(Map m) { groovy.json.JsonOutput.toJson(m) }
def runR(String script) {
    def r = study().runners.r
    def lib = r.lib ? " --lib ${r.lib}" : ''
    "${r.command} ${study().pipeline_dir}/scripts/${script}${lib}"
}
def runPy(String script) { "${study().runners.gen.command} ${study().pipeline_dir}/${script}" }
def ctr(String label, boolean gpu) {
    // container + its options for a task (null when the profile runs on the host)
    [image: study().runners[label].container,
     options: ([study().apptainer.run_options] + (gpu ? [study().apptainer.gpu_options] : [])).findAll { it }.join(' ')]
}
def setupLines(String label) { study().runners[label].setup ? study().runners[label].setup.join('\n') : '' }

// ---------------------------------------------------------------------------
process PREPARE {
    tag "${ds.name}"
    cpus { ds.resources.cpus }
    memory { ds.resources.memory }
    time { ds.resources.time }
    queue { ds.resources.queue }
    clusterOptions { ds.resources.cluster_options }
    container { study().runners.r.container }
    containerOptions { ctr('r', false).options }
    beforeScript { setupLines('r') }
    publishDir path: { "${study().outdir}/datasets/${ds.name}" }, mode: study().publish_mode, pattern: '{units.txt,bundle/summary.tsv}'

    input:
    val ds

    output:
    tuple val(ds.name), path('bundle'), emit: bundle
    tuple val(ds.name), path('units.txt'), emit: units

    script:
    """
    cat > params.json <<'JSON'
${J(ds + [caches: study().caches, code: ds.code])}
JSON
    ${runR('study_prepare.R')} --params params.json --out bundle
    cp bundle/units.txt units.txt
    """
    stub:
    """
    mkdir -p bundle; printf 'u1\\nu2\\n' > bundle/units.txt; cp bundle/units.txt units.txt; touch bundle/summary.tsv
    """
}

process UNIT {
    tag "${t.id}/${unit}"
    cpus { t.resources.unit.cpus }
    memory { t.resources.unit.memory }
    time { t.resources.unit.time }
    queue { t.resources.unit.queue }
    clusterOptions { t.resources.unit.cluster_options }
    container { study().runners[t.label].container }
    containerOptions { ctr(t.label, t.resources.unit.gpu).options }
    beforeScript { setupLines(t.label) }
    publishDir path: { "${study().outdir}/tests/${t.id}/units" }, mode: study().publish_mode

    input:
    tuple val(t), val(unit), path(bundle), path(upstream, stageAs: 'upstream/*')

    output:
    tuple val(t.id), path("${unit}")

    script:
    def pj = J([test: t, unit: unit, caches: study().caches, deconv2sc_src: study().deconv2sc_src,
                compass_method: study().compass_method, code: t.code])
    def cmd = t.label == 'gen' ? runPy(t.script) : runR(t.script)
    """
    cat > params.json <<'JSON'
${pj}
JSON
    mkdir -p '${unit}'
    ${cmd} --params params.json --bundle ${bundle} --unit '${unit}' --upstream upstream --out '${unit}'
    """
    stub:
    """
    mkdir -p '${unit}'; touch '${unit}/estimates.csv'
    """
}

process DERIVE {
    tag "${t.id}"
    cpus { t.resources.derive.cpus }
    memory { t.resources.derive.memory }
    time { t.resources.derive.time }
    queue { t.resources.derive.queue }
    clusterOptions { t.resources.derive.cluster_options }
    container { study().runners.r.container }
    containerOptions { ctr('r', false).options }
    beforeScript { setupLines('r') }
    publishDir path: { "${study().outdir}/tests/${t.id}" }, mode: study().publish_mode

    input:
    tuple val(t), path(bundle), path(upstream, stageAs: 'upstream/*')

    output:
    tuple val(t.id), path('out')

    script:
    """
    cat > params.json <<'JSON'
${J([test: t, code: t.code])}
JSON
    mkdir -p out
    ${runR(t.script)} --params params.json --bundle ${bundle} --upstream upstream --out out
    """
    stub:
    """
    mkdir -p out; touch out/estimates.csv out/scores.csv
    """
}

process SCORE {
    tag "${t.id}"
    cpus { t.resources.score.cpus }
    memory { t.resources.score.memory }
    time { t.resources.score.time }
    queue { t.resources.score.queue }
    clusterOptions { t.resources.score.cluster_options }
    container { study().runners.r.container }
    containerOptions { ctr('r', false).options }
    beforeScript { setupLines('r') }
    publishDir path: { "${study().outdir}/tests/${t.id}" }, mode: study().publish_mode

    input:
    tuple val(t), path(bundle), path(units, stageAs: 'units/*'), path(compare, stageAs: 'compare/*')

    output:
    tuple val(t.id), path('out')

    script:
    """
    cat > params.json <<'JSON'
${J([test: t, code: t.code])}
JSON
    mkdir -p out
    ${runR('study_score.R')} --params params.json --bundle ${bundle} --units units --compare compare --out out
    """
    stub:
    """
    mkdir -p out; touch out/scores.csv out/tests.csv out/summary.md
    """
}

// ---------------------------------------------------------------------------
workflow {
    def S = study()
    def NO_FILE = file("${S.pipeline_dir}/assets/NO_FILE")
    def tests = S.tests
    def ds_ch = channel.fromList(S.datasets)
    PREPARE(ds_ch)
    def bundles = PREPARE.out.bundle                                   // (ds, bundle)
    def units = PREPARE.out.units
        .flatMap { ds, f -> f.readLines().findAll { it.trim() }.collect { u -> [ds, u.trim()] } }

    // stage 1: per-unit tests with no upstream
    def unit_tests = channel.fromList(tests.findAll { it.stage == 'unit' }).map { t -> [t.dataset, t] }
    // params.units (optional) runs a test on those units only, e.g. a quick test run
    def u1_in = unit_tests.combine(units, by: 0)                       // (ds, t, unit)
        .filter { ds, t, u -> !t.params?.units || (u in t.params.units) }
        .combine(bundles, by: 0)                                       // (ds, t, unit, bundle)
        .map { ds, t, u, b -> [t, u, b, [NO_FILE]] }

    // stage 3 runs after DERIVE: build its inputs below and feed one UNIT call
    def derive_tests = tests.findAll { it.stage == 'derive' }
    def unit2_tests = tests.findAll { it.stage == 'unit2' }

    UNIT(u1_in.mix(channel.empty()))
    def unit_out = UNIT.out                                            // (tid, unitdir)

    // stage 2: derive tests over their upstream test's collected unit outputs
    def up_by_id = unit_out.groupTuple()                                // (tid, [dirs])
    def d_in = channel.fromList(derive_tests).map { t -> [t.from, t] }
        .combine(up_by_id, by: 0)                                      // (from, t, dirs)
        .map { from, t, dirs -> [t.dataset, t, dirs] }
        .combine(bundles, by: 0)
        .map { ds, t, dirs, b -> [t, b, dirs] }
    DERIVE(d_in)

    // stage 3: unit2 tests per unit, with their DERIVE test's output
    def u2_in = channel.fromList(unit2_tests).map { t -> [t.from, t] }
        .combine(DERIVE.out, by: 0)                                    // (from, t, deriveDir)
        .map { from, t, dd -> [t.dataset, t, dd] }
        .combine(units, by: 0)                                         // (ds, t, dd, unit)
        .filter { ds, t, dd, u -> !t.params?.units || (u in t.params.units) }
        .combine(bundles, by: 0)
        .map { ds, t, dd, u, b -> [t, u, b, [dd]] }
    UNIT2(u2_in)

    // stage 4: score every unit-level test
    def by_id = tests.collectEntries { [it.id, it] }
    def grouped = unit_out.mix(UNIT2.out).groupTuple()                // (tid, [unit dirs])
    // a generative test with params.compare_with also gets that sampling test's unit dirs
    def compare = grouped.mix(channel.of(['__none__', [NO_FILE]]))
    def s_in = grouped
        .map { tid, dirs -> [by_id[tid].params?.compare_with ?: '__none__', tid, dirs] }
        .combine(compare, by: 0)                                       // (cmp, tid, dirs, cdirs)
        .map { cmp, tid, dirs, cdirs -> [by_id[tid].dataset, by_id[tid], dirs, cdirs] }
        .combine(bundles, by: 0)
        .map { ds, t, dirs, cdirs, b -> [t, b, dirs, cdirs] }
    SCORE(s_in)

    // stage 5: one task per test x figure script, over that test's published tables
    def figs = S.figures ?: [:]
    def f_in = SCORE.out.mix(DERIVE.out)                               // (tid, dir)
        .flatMap { tid, d -> (figs[tid] ?: []).collect { f -> [f, d] } }
    FIGURES(f_in)
}

process FIGURES {
    tag "${f.id}/${f.script}"
    cpus { f.resources.cpus }
    memory { f.resources.memory }
    time { f.resources.time }
    queue { f.resources.queue }
    clusterOptions { f.resources.cluster_options }
    container { study().runners.r.container }
    containerOptions { ctr('r', false).options }
    beforeScript { setupLines('r') }
    publishDir path: { "${study().outdir}/tests/${f.id}" }, mode: study().publish_mode

    input:
    tuple val(f), path(results, stageAs: 'results')

    output:
    tuple val(f.id), path('out/*.png')   // single files, so publishing never replaces the scores' folder

    script:
    """
    mkdir -p out
    ${runR('figures/' + f.script)} --test-dir results --out out
    """
    stub:
    """
    mkdir -p out; touch out/figure_benchmark${f.benchmark}.png
    """
}

// UNIT2 is UNIT under another name (Nextflow runs a process once per workflow)
process UNIT2 {
    tag "${t.id}/${unit}"
    cpus { t.resources.unit.cpus }
    memory { t.resources.unit.memory }
    time { t.resources.unit.time }
    queue { t.resources.unit.queue }
    clusterOptions { t.resources.unit.cluster_options }
    container { study().runners[t.label].container }
    containerOptions { ctr(t.label, t.resources.unit.gpu).options }
    beforeScript { setupLines(t.label) }
    publishDir path: { "${study().outdir}/tests/${t.id}/units" }, mode: study().publish_mode

    input:
    tuple val(t), val(unit), path(bundle), path(upstream, stageAs: 'upstream/*')

    output:
    tuple val(t.id), path("${unit}")

    script:
    def pj = J([test: t, unit: unit, caches: study().caches, code: t.code])
    """
    cat > params.json <<'JSON'
${pj}
JSON
    mkdir -p '${unit}'
    ${runR(t.script)} --params params.json --bundle ${bundle} --unit '${unit}' --upstream upstream --out '${unit}'
    """
    stub:
    """
    mkdir -p '${unit}'; touch '${unit}/estimates.csv'
    """
}
