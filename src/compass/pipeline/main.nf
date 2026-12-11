#!/usr/bin/env nextflow
/*
 * compass -- Nextflow pipeline
 *
 * Launched by the `compass` CLI, which resolves the YAML configs into one
 * params file and an execution config. params.mode picks the workflow
 * (Nextflow's strict parser has no -entry):
 *
 *   mode: atlas          ATLAS: per-lineage atlases -> one merged reference
 *   mode: run (default)  BENCHMARK: contexts x resolutions x methods
 *
 * BULK. A context with `bulk: {source: simulation}` brings its own pseudo-bulk
 * and truth (a simulation record, e.g. sigNATURE): no query, no label
 * transfer; COMPASS runs once, raw signature, pseudo-bulk settings.
 * A context without `bulk:` is deconvolved on a pseudo-bulk simulated
 * from its labelled query cells (cellGeometry::simulate_bulk): one COMPASS run,
 * raw signature, pseudo-bulk settings. A context with `bulk:` uses that real
 * bulk with the real-bulk settings and runs COMPASS twice: raw signature
 * ("COMPASS") and signal-amplified signature ("COMPASS_sm").
 *
 * CACHING. Every process receives ONLY its own settings as a JSON value plus
 * a hash of the code it runs. Nextflow's -resume hashes those together with
 * the input files, so a task re-runs exactly when its settings, its inputs or
 * its code change -- e.g. editing steps/pseudobulk.yml re-runs pseudobulk,
 * deconvolution and collect, but not the query, the reference or the label
 * transfer.
 */
nextflow.enable.dsl = 2
def J(Map m) { groovy.json.JsonOutput.toJson(m) }
def RS(String step) {
    def lib = params.r_lib ? " --lib ${params.r_lib}" : ''
    "${params.rscript} ${params.pipeline_dir}/scripts/${step}.R${lib}"
}
def code(String step) { params.code[step] }
// settings for one deconvolution task (method = what runs, variant = reported name)
def decJson(c, r, mname, variant, cfg, bulkKind) {
    J([context: c, resolution: r, method: mname, variant: variant, bulk_kind: bulkKind,
       method_config: cfg, deconv2sc_src: params.deconv2sc_src,
       scoring: [coverage_level: params.scoring.coverage_level, se_type: params.scoring.se_type]])
}

// ---------------------------------------------------------------------------
process MERGE_ATLAS {
    tag "${params.merge?.name}"
    publishDir path: { "${params.merge.out_dir}" }, mode: params.publish_mode

    input:
    val pjson
    val code_hash
    path inputs, stageAs: 'in??/*'

    output:
    path 'merged.rds'
    path 'metadata_summary.tsv'
    path 'state_counts.tsv'
    path 'genes.txt'

    script:
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('merge_atlas')} --params params.json
    """
    stub:
    """
    touch merged.rds metadata_summary.tsv state_counts.tsv genes.txt
    """
}

process CONTEXT_REFERENCE {
    tag "${ctx}/${res}"
    publishDir path: { "${params.outdir}/${ctx}/${res}" }, mode: params.publish_mode,
               pattern: '{reference_summary.tsv,states.txt}'

    input:
    tuple val(ctx), val(res), val(pjson)
    path atlas
    val code_hash

    output:
    tuple val(ctx), val(res), path('reference.rds'), path('states.txt'), emit: ref
    tuple val(ctx), val(res), path("${res}.lib_per_state.rds"),          emit: lib
    path 'reference_summary.tsv',                                         emit: summary

    script:
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('context_reference')} --params params.json --atlas ${atlas}
    mv lib_per_state.rds ${res}.lib_per_state.rds
    """
    stub:
    """
    touch reference.rds ${res}.lib_per_state.rds reference_summary.tsv
    printf 'CD4_c0_Tcm\\nCD8_c1_Tex\\n' > states.txt
    """
}

process QUERY {
    tag "${ctx}"
    publishDir path: { "${params.outdir}/${ctx}" }, mode: params.publish_mode, pattern: 'query_summary.tsv'

    input:
    tuple val(ctx), path(qfile, stageAs: 'query_input/*'), val(pjson)
    val code_hash

    output:
    tuple val(ctx), path('query.rds'), emit: query
    path 'query_summary.tsv',          emit: summary

    script:
    def f = qfile.name == 'NO_FILE' ? '' : "--file ${qfile}"
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('query')} --params params.json ${f}
    """
    stub:
    """
    touch query.rds query_summary.tsv
    """
}

process LABEL_TRANSFER {
    tag "${ctx}/${res}"
    publishDir path: { "${params.outdir}/${ctx}/${res}" }, mode: params.publish_mode

    input:
    tuple val(ctx), val(res), path(query), path(reference), val(pjson)
    val code_hash

    output:
    tuple val(ctx), val(res), path('labels.tsv.gz'), emit: labels
    path 'label_summary.tsv',                         emit: summary

    script:
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('label_transfer')} --params params.json --query ${query} --reference ${reference}
    """
    stub:
    """
    touch labels.tsv.gz label_summary.tsv
    """
}

process BULK {
    tag "${ctx}/${res}"
    publishDir path: { "${params.outdir}/${ctx}/${res}" }, mode: params.publish_mode

    input:
    tuple val(ctx), val(res), path(query), path(labels), path(states), path(bulkfile, stageAs: 'bulk_input/*'), val(pjson)
    path genes
    val code_hash

    output:
    tuple val(ctx), val(res), path('bulk.rds'),         emit: bulk
    tuple val(ctx), val(res), path("${res}.truth.rds"), emit: truth
    path 'bulk_summary.tsv',                            emit: summary
    path 'truth_spread.tsv',                            emit: spread

    script:
    def b = bulkfile.name == 'NO_FILE' ? '' : "--bulk ${bulkfile}"
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('bulk')} --params params.json --query ${query} --labels ${labels} \\
        --states ${states} --genes ${genes} ${b}
    mv truth.rds ${res}.truth.rds
    """
    stub:
    """
    touch bulk.rds ${res}.truth.rds bulk_summary.tsv truth_spread.tsv
    """
}

process SIMULATION {
    tag "${ctx}/${res}"
    publishDir path: { "${params.outdir}/${ctx}/${res}" }, mode: params.publish_mode,
               pattern: '{bulk_summary.tsv,truth_spread.tsv,states.txt,*.truth.rds}'

    input:
    tuple val(ctx), val(res), val(cmps), path(files, stageAs: 'sim??/*'), val(pjson)
    val code_hash

    output:
    tuple val(ctx), val(res), path('bulk.rds'),                  emit: bulk
    tuple val(ctx), val(res), path("${res}.truth.rds"),          emit: truth
    tuple val(ctx), val(res), path('states.txt'),                emit: states
    tuple val(ctx), val(res), path("${res}.lib_per_state.rds"),  emit: lib
    path 'bulk_summary.tsv',                                     emit: summary
    path 'truth_spread.tsv',                                     emit: spread

    script:
    def fl = [cmps, files instanceof List ? files : [files]].transpose()
        .collect { cf -> "${cf[0]}=${cf[1]}" }.join(' ')
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('simulation')} --params params.json --files ${fl}
    mv truth.rds ${res}.truth.rds
    mv lib_per_state.rds ${res}.lib_per_state.rds
    """
    stub:
    """
    touch bulk.rds ${res}.truth.rds ${res}.lib_per_state.rds bulk_summary.tsv truth_spread.tsv
    printf 'CD4_c0_Tcm\nCD8_c1_Tex\n' > states.txt
    """
}

process COMPASS_MARKERS {
    tag "${ctx}/${res}"
    publishDir path: { "${params.outdir}/${ctx}/${res}/compass_markers" }, mode: params.publish_mode

    input:
    tuple val(ctx), val(res), val(amplify), path(states), val(pjson)
    path atlas
    val code_hash

    output:
    tuple val(ctx), val(res), path('markers_raw.rds'),               emit: raw
    tuple val(ctx), val(res), path('markers_sm.rds'), optional: true, emit: sm
    path '*', emit: all

    script:
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('compass_markers')} --params params.json --atlas ${atlas} --states ${states}
    """
    stub:
    def sm = amplify ? 'markers_sm.rds' : ''
    """
    touch markers_raw.rds ${sm}
    """
}

process DECONVOLVE {
    tag "${variant}: ${ctx}/${res}"
    publishDir path: { "${params.outdir}/${ctx}/${res}/fits" }, mode: params.publish_mode

    input:
    tuple val(ctx), val(res), val(variant), path(bulk), path(markers), val(pjson)
    val code_hash

    output:
    tuple val(ctx), val(res), val(variant), path("${ctx}__${res}__${variant}.fit.rds")

    script:
    def mk = markers.name == 'NO_FILE' ? '' : "--markers ${markers}"
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('deconvolve')} --params params.json --bulk ${bulk} ${mk}
    mv fit.rds ${ctx}__${res}__${variant}.fit.rds
    """
    stub:
    """
    touch ${ctx}__${res}__${variant}.fit.rds
    """
}

process COLLECT {
    tag "${ctx}"
    publishDir path: { "${params.outdir}/${ctx}" }, mode: params.publish_mode

    input:
    tuple val(ctx), path(fits), path(truths), path(libs), val(pjson)
    val code_hash

    output:
    path 'metrics_pooled_with_context.csv', emit: metrics, optional: true
    path '*.{csv,png}',                     emit: all

    script:
    def tr = truths.collect { f -> "${f.name.replace('.truth.rds', '')}=${f.name}" }.join(' ')
    def lb = libs.collect   { f -> "${f.name.replace('.lib_per_state.rds', '')}=${f.name}" }.join(' ')
    """
    cat > params.json <<'EOF'
${pjson}
EOF
    ${RS('collect')} --params params.json --fits ${fits.join(' ')} --truths ${tr} --libs ${lb}
    """
    stub:
    """
    echo "context,method,r2" > metrics_pooled_with_context.csv
    touch fig_metrics_bars.png
    """
}

process SUMMARISE_RUN {
    publishDir path: { "${params.outdir}" }, mode: params.publish_mode

    input:
    path tables, stageAs: 't???/*'
    val code_hash

    output:
    path 'run_*'

    script:
    """
    echo '{}' > params.json
    ${RS('summarise_run')} --params params.json --tables ${tables.join(' ')}
    """
    stub:
    """
    touch run_metrics_pooled.csv
    """
}

// ---------------------------------------------------------------------------
workflow ATLAS {
    def m = params.merge
    def lins = m.inputs.keySet().toList()
    def files = lins.collect { L -> file(m.inputs[L], checkIfExists: true) }
    // the script sees inputs at in01/<name>, in02/<name>, ... in this order
    def staged = [:]
    lins.eachWithIndex { L, i -> staged[L] = String.format('in%02d/%s', i + 1, files[i].name) }
    def pm = new LinkedHashMap(m.params)
    pm.inputs = staged
    MERGE_ATLAS(J(pm), code('merge_atlas'), channel.value(files))
}

workflow BENCHMARK {
    // deconvolution reference (COMPASS signature, gene universe) and the
    // label-transfer reference (ProjecTILs) -- the same atlas unless main.yml
    // names a different one under atlas.label_transfer
    def atlas    = channel.value(file(params.atlas.deconvolution.merged_rds, checkIfExists: true))
    def genes    = channel.value(file(params.atlas.deconvolution.genes_txt,  checkIfExists: true))
    def lt_atlas = channel.value(file(params.atlas.label_transfer.merged_rds, checkIfExists: true))
    def lt    = params.label_transfer
    def ctxs  = params.contexts
    def ress  = params.resolutions
    // contexts whose bulk + truth come from a simulation record skip the
    // query, the reference and the label transfer
    def obs   = ctxs.findAll { c -> c.bulk_kind != 'simulation' }

    // ---- per (context, resolution) parameter sets --------------------------
    def no_file = file("${projectDir}/assets/NO_FILE")
    def kind    = ctxs.collectEntries { c -> [c.name, c.bulk_kind] }
    def compass = params.methods.find { mm -> mm.name == 'COMPASS' }
    def ref_params = []
    def mk_params  = []
    def sim_params = []
    ctxs.each { c -> ress.each { r ->
        if (c.bulk_kind == 'simulation') {
            def sp = c.simulation
            def byres = sp.by_resolution ?: [:]
            def files = (byres[r.name] ?: [:]).files ?: sp.files
            def cmps  = files.keySet().toList()
            sim_params << [c.name, r.name, cmps, cmps.collect { k -> file(files[k], checkIfExists: true) },
                           J([context: c.name, resolution: r.name,
                              simulation: [bulk_slot: sp.bulk_slot, truth_slot: sp.truth_slot,
                                           merge: sp.merge]])]
        } else {
            ref_params << [c.name, r.name, J([context: c.name, resolution: r.name, res_col: r.res_col,
                            assay: params.atlas.label_transfer.assay, atlas_filter: c.label_atlas_filter,
                            reference: lt.reference, gate: lt.gate, seed: lt.reference.seed])]
        }
        if (compass) {
            def amp = c.bulk_kind == 'bulk'
            mk_params << [c.name, r.name, amp, J([context: c.name, resolution: r.name, res_col: r.res_col,
                        atlas_filter: c.atlas_filter, amplify: amp,
                        markers: compass.config.markers ?: [:],
                        marker_pipeline: compass.config.marker_pipeline ?: [:],
                        deconv2sc_src: params.deconv2sc_src,
                        use_library: compass.config.use_library ?: false])]
        }
    } }

    CONTEXT_REFERENCE(channel.fromList(ref_params), lt_atlas, code('context_reference'))

    SIMULATION(channel.fromList(sim_params), code('simulation'))

    QUERY(channel.fromList(obs.collect { c ->
              [c.name, c.query_file ? file(c.query_file, checkIfExists: true) : no_file,
               J([context: c.name, query: c.query, cache_dir: params.curated_atlas_cache])] }),
          code('query'))

    // ---- label transfer: query (per context) x reference (per context, res) --
    def lt_in = QUERY.out.query                      // unique key per context
        .cross(CONTEXT_REFERENCE.out.ref) { x -> x[0] }
        .map { q, r -> [r[0], r[1], q[1], r[2],
                        J([context: r[0], resolution: r[1],
                           label_transfer: [gate: lt.gate, projection: lt.projection, keep: lt.keep]])] }
    LABEL_TRANSFER(lt_in, code('label_transfer'))

    // ---- bulk: pseudo-bulk from the query cells, or the context's real bulk --
    def bulk_file = obs.collectEntries { c -> [c.name, c.bulk_file ? file(c.bulk_file, checkIfExists: true) : no_file] }
    def bulk_cfg  = ctxs.collectEntries { c -> [c.name, c.bulk] }
    def pb_cfg    = ctxs.collectEntries { c -> [c.name, c.pseudobulk] }
    // the state list each context's signature is built on: the label
    // reference's kept states, or the simulation's truth states
    def states = CONTEXT_REFERENCE.out.ref.map { c, r, _ref, st -> [[c, r], st] }
        .mix(SIMULATION.out.states.map { c, r, st -> [[c, r], st] })
    // cross(): the SOURCE channel must have unique keys (one query per
    // context); the argument side may repeat them (one label set per resolution)
    def bulk_in = QUERY.out.query
        .cross(LABEL_TRANSFER.out.labels) { x -> x[0] }
        .map { q, l -> [[l[0], l[1]], q[1], l[2]] }
        .join(states)
        .map { key, q, lab, st -> [key[0], key[1], q, lab, st, bulk_file[key[0]],
                                   J([context: key[0], resolution: key[1], bulk_kind: kind[key[0]],
                                      pseudobulk: pb_cfg[key[0]], bulk: bulk_cfg[key[0]]])] }
    BULK(bulk_in, genes, code('bulk'))

    // ---- deconvolution ------------------------------------------------------
    def bulk_keyed = BULK.out.bulk.mix(SIMULATION.out.bulk).map { c, r, b -> [[c, r], b] }
    def dec_in = channel.empty()
    if (compass) {
        // the signature covers exactly the states the reference kept, so the
        // estimate and the truth (labels from that reference) share one state set
        def mk_in = channel.fromList(mk_params).map { c, r, amp, js -> [[c, r], amp, js] }
            .join(states)
            .map { key, amp, js, st -> [key[0], key[1], amp, st, js] }
        COMPASS_MARKERS(mk_in, atlas, code('compass_markers'))
        // raw signature: every context (pseudo-bulk or real-bulk settings by kind)
        dec_in = dec_in.mix(
            bulk_keyed.join(COMPASS_MARKERS.out.raw.map { c, r, m -> [[c, r], m] })
                .map { key, b, m -> [key[0], key[1], 'COMPASS', b, m,
                                     decJson(key[0], key[1], 'COMPASS', 'COMPASS', compass.config, kind[key[0]])] })
        // signal-amplified signature: real-bulk contexts only
        dec_in = dec_in.mix(
            bulk_keyed.join(COMPASS_MARKERS.out.sm.map { c, r, m -> [[c, r], m] })
                .map { key, b, m -> [key[0], key[1], 'COMPASS_sm', b, m,
                                     decJson(key[0], key[1], 'COMPASS', 'COMPASS_sm', compass.config, kind[key[0]])] })
    }
    params.methods.findAll { mm -> mm.name != 'COMPASS' }.each { mm ->
        dec_in = dec_in.mix(bulk_keyed.map { key, b -> [key[0], key[1], mm.name, b, no_file,
            decJson(key[0], key[1], mm.name, mm.name, mm.config, kind[key[0]])] })
    }
    DECONVOLVE(dec_in, code('deconvolve'))

    // ---- collect per context -----------------------------------------------
    def kinds = params.methods.collectEntries { mm -> [mm.name, mm.abundance_kind] }
    if (compass) kinds['COMPASS_sm'] = compass.abundance_kind
    def fits   = DECONVOLVE.out.map { c, _r, _m, f -> [c, f] }.groupTuple()
    def truths = BULK.out.truth.mix(SIMULATION.out.truth).map { c, _r, t -> [c, t] }.groupTuple()
    def libs   = CONTEXT_REFERENCE.out.lib.mix(SIMULATION.out.lib).map { c, _r, l -> [c, l] }.groupTuple()
    def col_in = fits.join(truths).join(libs).map { c, f, t, l ->
        [c, f, t, l, J([context: c, scoring: params.scoring, abundance_kind: kinds,
                        compartments: params.atlas.deconvolution.lineages])] }
    COLLECT(col_in, code('collect'))

    // ---- run-level tables ---------------------------------------------------
    def tables = COLLECT.out.metrics
        .mix(LABEL_TRANSFER.out.summary, BULK.out.summary, BULK.out.spread,
             CONTEXT_REFERENCE.out.summary, SIMULATION.out.summary, SIMULATION.out.spread)
        .collect()
    SUMMARISE_RUN(tables, code('summarise_run'))
}

// ---------------------------------------------------------------------------
workflow {
    if (params.mode == 'atlas') {
        ATLAS()
    } else {
        BENCHMARK()
    }
}
