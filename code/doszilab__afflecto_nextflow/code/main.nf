// nextflow.enable.dsl=2
//
//
// process DISCOVER_INPUTS {
//
//     container params.preprocess_container
//
//     tag "discover_inputs"
//
//     publishDir "${params.outdir}/input_discovery", mode: 'copy'
//
//     input:
//     val input_dir_abs
//
//     output:
//     path "input_manifest.tsv", emit: manifest
//     path "input_discovery_summary.json", emit: summary
//
//     script:
//     """
//     python3 ${projectDir}/bin/discover_inputs.py \
//       --input-dir ${input_dir_abs} \
//       --region-mode ${params.region_mode} \
//       --manifest input_manifest.tsv \
//       --summary input_discovery_summary.json
//     """
// }
//
//
// process PREPARE_REGIONS {
//
//     container params.preprocess_container
//
//     tag "${accession}"
//
//     input:
//     tuple val(accession), path(structure), path(tsv), val(status)
//
//     output:
//     tuple val(accession), path(structure), path("${accession}.tsv"), path("${accession}.region_meta.json"), emit: regions
//
//     script:
//     def tsv_arg = tsv ? "--tsv ${tsv}" : ""
//
//     """
//     python3 ${projectDir}/bin/prepare_regions.py \
//       --accession ${accession} \
//       --structure ${structure} \
//       --region-mode ${params.region_mode} \
//       ${tsv_arg} \
//       --out-tsv ${accession}.tsv \
//       --meta-json ${accession}.region_meta.json \
//       --dssp-bin ${params.dssp_bin} \
//       --dssp-version ${params.dssp_version} \
//       --plddt-cutoff ${params.plddt_cutoff} \
//       --contact-dist ${params.contact_dist} \
//       --shortest-rigid ${params.shortest_rigid} \
//       --shortest-flexible ${params.shortest_flexible} \
//       --short-rigid-threshold ${params.short_rigid_threshold} \
//       --contacts-cutoff ${params.contacts_cutoff} \
//       --contacts-cutoff-normed ${params.contacts_cutoff_normed} \
//       --tertcont-filt-cutoff ${params.tertcont_filt_cutoff} \
//       --max-prot-len ${params.max_prot_len} \
//       --ca-continuity-max ${params.ca_continuity_max}
//     """
// }
//
//
// process MAKE_FRESA_PARAMS {
//
//     container params.preprocess_container
//
//     tag "${accession}"
//
//     input:
//     tuple val(accession), path(structure), path(regions_tsv), path(region_meta)
//
//     output:
//     tuple val(accession), path("${accession}.${structure.getExtension()}"), path("${accession}_params.txt"), path("${accession}.params_meta.json"), path(regions_tsv), path(region_meta), emit: params
//
//     script:
//     def ext = structure.getExtension()
//     def out_structure = "${accession}.${ext}"
//
//     """
//     python3 ${projectDir}/bin/make_fresa_params.py \
//       --accession ${accession} \
//       --structure ${structure} \
//       --regions-tsv ${regions_tsv} \
//       --out-params ${accession}_params.txt \
//       --out-structure ${out_structure} \
//       --meta-json ${accession}.params_meta.json \
//       --db-trs ${params.db_trs} \
//       --db-srs ${params.db_srs} \
//       --n-conformers ${params.n_conformers} \
//       --fresa-threads ${params.fresa_threads} \
//       --use-TRS ${params.use_TRS}
//     """
// }
//
//
// process RUN_FRESA {
//
//     tag "${accession}"
//
//     cpus params.fresa_threads
//     time "${params.fresa_timeout_min + 10}m"
//
//     publishDir "${params.outdir}", mode: 'copy'
//
//     input:
//     tuple val(accession), path(structure), path(old_params_file), path(params_meta), path(regions_tsv), path(region_meta)
//
//     output:
//     path "${accession}", emit: protein_dir
//
//     script:
//     def ext = structure.getExtension()
//     def run_dir = "${accession}"
//     def use_apptainer_flag = params.use_apptainer ? "--use-apptainer" : ""
//
//     """
//     mkdir -p ${run_dir}
//
//     python3 ${projectDir}/bin/make_fresa_params.py \
//       --accession ${accession} \
//       --structure ${structure} \
//       --regions-tsv ${regions_tsv} \
//       --out-params ${run_dir}/${accession}_params.txt \
//       --out-structure ${run_dir}/${accession}.${ext} \
//       --meta-json ${run_dir}/${accession}.params_meta.json \
//       --db-trs ${params.db_trs} \
//       --db-srs ${params.db_srs} \
//       --n-conformers ${params.n_conformers} \
//       --fresa-threads ${params.fresa_threads} \
//       --use-TRS ${params.use_TRS}
//
//     cp ${regions_tsv} ${run_dir}/${accession}.tsv
//     cp ${region_meta} ${run_dir}/${accession}.region_meta.json
//
//     python3 ${projectDir}/bin/run_fresa.py \
//       --accession ${accession} \
//       --params-file ${run_dir}/${accession}_params.txt \
//       --run-dir ${run_dir} \
//       ${use_apptainer_flag} \
//       --apptainer-bin ${params.apptainer_bin} \
//       --container ${params.fresa_container} \
//       --fresa-binary ${params.fresa_binary} \
//       --binds "${params.apptainer_binds}" \
//       --requested-conformers ${params.n_conformers} \
//       --timeout-min ${params.fresa_timeout_min} \
//       --meta-json ${run_dir}/${accession}.fresa_meta.json
//     """
// }
//
//
// workflow {
//
//     if (!params.input_dir) {
//         error "Missing required parameter: --input_dir"
//     }
//
//     if (!(params.region_mode in ['auto', 'tsv'])) {
//         error "Invalid --region_mode '${params.region_mode}'. Use: auto or tsv"
//     }
//
//     input_dir_abs = file(params.input_dir).toAbsolutePath().toString()
//
//     discovery = DISCOVER_INPUTS(input_dir_abs)
//
//     proteins_ch = discovery.manifest
//         .splitCsv(header: true, sep: '\t')
//         .filter { row ->
//             row.status in ['usable_auto', 'usable_tsv']
//         }
//         .map { row ->
//             def accession = row.accession
//             def structure = file(row.structure_path)
//             def tsv = row.tsv_path == 'NA' ? null : file(row.tsv_path)
//             def status = row.status
//
//             tuple(accession, structure, tsv, status)
//         }
//
//     prepared_regions = PREPARE_REGIONS(proteins_ch)
//
//     fresa_params = MAKE_FRESA_PARAMS(prepared_regions.regions)
//
//     RUN_FRESA(fresa_params.params)
// }

nextflow.enable.dsl=2


// Quote one argument for the Bash task script or Apptainer launcher.
def shellArg(value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}


process DISCOVER_INPUTS {

    container params.preprocess_container
    containerOptions { "-B ${shellArg(projectDir.toString() + '/bin')} -B ${shellArg(input_dir_abs)}" }

    tag "discover_inputs"

    publishDir "${params.outdir}/input_discovery", mode: 'copy'

    input:
    val input_dir_abs
    val input_filenames

    output:
    path "input_manifest.tsv", emit: manifest
    path "input_discovery_summary.json", emit: summary

    script:
    """
    python3 ${shellArg("${projectDir}/bin/discover_inputs.py")} \
      --input-dir ${shellArg(input_dir_abs)} \
      --region-mode ${params.region_mode} \
      --manifest input_manifest.tsv \
      --summary input_discovery_summary.json
    """
}


process PREPARE_REGIONS {

    container params.preprocess_container
    containerOptions { "-B ${shellArg(projectDir.toString() + '/bin')}" }

    tag "${accession}"

    input:
    tuple val(accession), path(structure), path(tsv, stageAs: 'annotation/*'), val(status)

    output:
    tuple val(accession), path(structure), path("${accession}.tsv"), path("${accession}.region_meta.json"), optional: true, emit: regions
    path("${accession}.rejected.json"), optional: true, emit: rejected

    script:
    def tsv_arg = status == 'usable_tsv' ? "--tsv ${shellArg(tsv)}" : ""

    """
    python3 ${shellArg("${projectDir}/bin/prepare_regions.py")} \
      --accession ${shellArg(accession)} \
      --structure ${shellArg(structure)} \
      --region-mode ${params.region_mode} \
      ${tsv_arg} \
      --out-tsv ${shellArg("${accession}.tsv")} \
      --meta-json ${shellArg("${accession}.region_meta.json")} \
      --dssp-bin ${shellArg(params.dssp_bin)} \
      --dssp-version ${params.dssp_version} \
      --plddt-cutoff ${params.plddt_cutoff} \
      --contact-dist ${params.contact_dist} \
      --shortest-rigid ${params.shortest_rigid} \
      --shortest-flexible ${params.shortest_flexible} \
      --short-rigid-threshold ${params.short_rigid_threshold} \
      --contacts-cutoff ${params.contacts_cutoff} \
      --contacts-cutoff-normed ${params.contacts_cutoff_normed} \
      --tertcont-filt-cutoff ${params.tertcont_filt_cutoff} \
      --max-prot-len ${params.max_prot_len} \
      --ca-continuity-max ${params.ca_continuity_max} \
      --rejection-json ${shellArg("${accession}.rejected.json")}
    """
}


process MAKE_FRESA_PARAMS {

    container params.preprocess_container
    containerOptions { "-B ${shellArg(projectDir.toString() + '/bin')}" }

    tag "${accession}"

    input:
    tuple val(accession), path(structure), path(regions_tsv), path(region_meta)

    output:
    tuple val(accession), path("${accession}.${structure.getExtension()}"), path("${accession}_params.txt"), path("${accession}.params_meta.json"), path(regions_tsv), path(region_meta), emit: params

    script:
    def ext = structure.getExtension()
    def out_structure = "${accession}.${ext}"

    """
    python3 ${shellArg("${projectDir}/bin/make_fresa_params.py")} \
      --accession ${shellArg(accession)} \
      --structure ${shellArg(structure)} \
      --regions-tsv ${shellArg(regions_tsv)} \
      --out-params ${shellArg("${accession}_params.txt")} \
      --out-structure ${shellArg(out_structure)} \
      --meta-json ${shellArg("${accession}.params_meta.json")} \
      --db-trs ${shellArg(params.db_trs)} \
      --db-srs ${shellArg(params.db_srs)} \
      --n-conformers ${params.n_conformers} \
      --fresa-threads ${params.fresa_threads} \
      --use-TRS ${params.use_TRS} \
      --place-sidechains ${params.place_sidechains}
    """
}


process RUN_FRESA {

    tag "${accession}"

    cpus params.fresa_threads
    time "${params.fresa_timeout_min + 10}m"

    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(accession), path(structure), path(old_params_file), path(params_meta), path(regions_tsv), path(region_meta)

    output:
    path "${accession}", emit: protein_dir

    script:
    def ext = structure.getExtension()
    def run_dir = "${accession}"
    def use_apptainer_flag = params.use_apptainer.toString() == 'true' ? "--use-apptainer" : ""

    """
    mkdir -p ${shellArg(run_dir)}

    python3 ${shellArg("${projectDir}/bin/make_fresa_params.py")} \
      --accession ${shellArg(accession)} \
      --structure ${shellArg(structure)} \
      --regions-tsv ${shellArg(regions_tsv)} \
      --out-params ${shellArg("${run_dir}/${accession}_params.txt")} \
      --out-structure ${shellArg("${run_dir}/${accession}.${ext}")} \
      --meta-json ${shellArg("${run_dir}/${accession}.params_meta.json")} \
      --db-trs ${shellArg(params.db_trs)} \
      --db-srs ${shellArg(params.db_srs)} \
      --n-conformers ${params.n_conformers} \
      --fresa-threads ${params.fresa_threads} \
      --use-TRS ${params.use_TRS} \
      --place-sidechains ${params.place_sidechains}

    cp ${shellArg(regions_tsv)} ${shellArg("${run_dir}/${accession}.tsv")}
    cp ${shellArg(region_meta)} ${shellArg("${run_dir}/${accession}.region_meta.json")}

    python3 ${shellArg("${projectDir}/bin/run_fresa.py")} \
      --accession ${shellArg(accession)} \
      --params-file ${shellArg("${run_dir}/${accession}_params.txt")} \
      --run-dir ${shellArg(run_dir)} \
      ${use_apptainer_flag} \
      --apptainer-bin ${shellArg(params.apptainer_bin)} \
      --container ${shellArg(params.fresa_container)} \
      --fresa-binary ${shellArg(params.fresa_binary)} \
      --binds ${shellArg(params.apptainer_binds)} \
      --requested-conformers ${params.n_conformers} \
      --timeout-min ${params.fresa_timeout_min} \
      --meta-json ${shellArg("${run_dir}/${accession}.fresa_meta.json")} || {
        rc=\$?
        [[ \$rc == 42 && -s ${shellArg("${run_dir}/${accession}.fresa_meta.json")} ]] || exit \$rc
      }
    """
}


process SUMMARIZE_FRESA {
    // Refresh the summary even on resume when the publication directory is reused.
    cache false

    input:
    path manifest
    path reports, stageAs: 'reports/*'

    script:
    def destination = file(params.outdir).toAbsolutePath()
    """
    python3 ${shellArg("${projectDir}/bin/summarize_fresa.py")} ${shellArg(manifest)} ${shellArg(destination)} ${shellArg(workflow.sessionId)} ${shellArg(workflow.runName)}
    """
}

workflow {

    if (!params.input_dir) {
        error "Missing required parameter: --input_dir"
    }

    if (!(params.region_mode in ['auto', 'tsv'])) {
        error "Invalid --region_mode '${params.region_mode}'. Use: auto or tsv"
    }

    ['use_TRS', 'use_apptainer', 'place_sidechains'].each { name ->
        if (!(params[name]?.toString() in ['true', 'false'])) {
            error "--${name} must be true or false"
        }
    }
    ['n_conformers', 'fresa_threads', 'fresa_timeout_min', 'max_prot_len',
                  'shortest_rigid', 'shortest_flexible', 'short_rigid_threshold'].each { name ->
        def value = params[name]?.toString()
        if (!value?.isInteger()) {
            error "--${name} must be an integer"
        }
        if (name in ['n_conformers', 'fresa_threads', 'fresa_timeout_min', 'max_prot_len'] && value.toInteger() <= 0) {
            error "--${name} must be positive"
        }
    }
    ['plddt_cutoff', 'contact_dist', 'contacts_cutoff', 'contacts_cutoff_normed',
                  'tertcont_filt_cutoff', 'ca_continuity_max'].each { name ->
        def value = params[name]?.toString()
        if (!value?.isDouble() || !Double.isFinite(value.toDouble())) {
            error "--${name} must be a finite number"
        }
    }

    input_dir_abs = file(params.input_dir).toAbsolutePath().toString()

    // Match the top-level file types scanned by discover_inputs.py.
    def entries = new File(input_dir_abs).listFiles()
    if (entries == null) {
        error "Cannot list input directory: ${input_dir_abs}"
    }
    def output = file(params.outdir).toFile()
    if (output.exists() && !output.isDirectory()) {
        error "Output path is not a directory: ${output}. Choose a directory with --outdir."
    }
    if (params.use_apptainer.toString() == 'true' && params.apptainer_binds) {
        params.apptainer_binds.tokenize(',').each { bind ->
            def source = new File(bind.trim().split(':', 2)[0])
            if (!source.isAbsolute() || !source.exists()) {
                error "Invalid --apptainer_binds source: ${source}. Use an existing absolute host path."
            }
        }
    }

    def input_filenames = entries.findAll { entry ->
        entry.isFile() && entry.name ==~ /(?i).+\.(pdb|ent|cif|mmcif|tsv)/
    }.collect { it.name }.sort()

    discovery = DISCOVER_INPUTS(input_dir_abs, input_filenames)

    proteins_ch = discovery.manifest
        .splitCsv(header: true, sep: '\t')
        .filter { row ->
            row.status in ['usable_auto', 'usable_tsv']
        }
        .map { row ->
            def accession = row.accession
            def structure = file(row.structure_path)
            def tsv = row.tsv_path == 'NA' ? [] : file(row.tsv_path)
            def status = row.status

            tuple(accession, structure, tsv, status)
        }

    prepared_regions = PREPARE_REGIONS(proteins_ch)

    fresa_params = MAKE_FRESA_PARAMS(prepared_regions.regions)

    attempts = RUN_FRESA(fresa_params.params)
    reports = attempts.protein_dir.map { dir -> dir.resolve("${dir.name}.fresa_meta.json") }
    SUMMARIZE_FRESA(discovery.manifest, reports.mix(prepared_regions.rejected).toList())
}
