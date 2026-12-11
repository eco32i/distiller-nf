include {
    getOutputDir;
    getSoftwareName;
    getMinResolution;
    isSingleFile;
    shouldBalanceFilter;
    toHictkBalanceArgs
} from './functions'

process MERGE_ZOOM {
    tag "library_group:${library_group} filter:${filter_name}"
    label 'process_high'
    publishDir "${getOutputDir('coolers_library_group')}", mode: params.publish_dir_mode

    input:
    val(filter_name)
    tuple val(library_group), path(coolers)

    output:
    tuple val(library_group), val(filter_name),
        path("${library_group}.${params.input.genome.assembly_name}.${filter_name}.${getMinResolution()}.cool"),
        path("${library_group}.${params.input.genome.assembly_name}.${filter_name}.${getMinResolution()}.mcool"), emit: output
    path "${library_group}.${params.input.genome.assembly_name}.${filter_name}.${getMinResolution()}.hic", optional: true, emit: hic
    path "*.version.txt", emit: version

    script:
    def min_res = getMinResolution()
    def assembly_name = params.input.genome.assembly_name
    def software = getSoftwareName(task.process)
    def bin_cfg = params['bin']

    def default_engine = params['default_bin_engine'] ?: 'cooler'
    def engine = (bin_cfg['engine'] ?: default_engine).toString().toLowerCase()
    boolean make_hic = (bin_cfg['make_hic'] != null ? bin_cfg['make_hic'] : false).toString().toBoolean()
    boolean do_balance = shouldBalanceFilter(filter_name.toString(), bin_cfg, true)
    def raw_balance_opts = (bin_cfg['balance_options'] != null ? bin_cfg['balance_options'] : '').toString()
    def out_prefix = "${library_group}.${assembly_name}.${filter_name}.${min_res}"
    def tmp_base = task.ext?.tmpdir ?: '/tmp'
    def hic_cmd = make_hic ? "hictk convert --force -t ${task.cpus} ${out_prefix}.mcool ${out_prefix}.hic" : ""

    if (engine == 'hictk') {
        def merge_cmd = isSingleFile(coolers)
            ? "ln -sf \$(readlink -f ${coolers}) ${out_prefix}.cool"
            : "hictk merge --force --tmpdir \"\$TASK_TMP_DIR\" -o ${out_prefix}.cool ${coolers}"
        def res_space = bin_cfg.resolutions.collect { r -> r as int }.sort().join(' ')
        def hictk_bal_args = toHictkBalanceArgs(raw_balance_opts)
        def hictk_bal_cmd = do_balance
            ? "hictk balance ice ${hictk_bal_args} --name weight --no-create-weight-link --in-memory -t ${task.cpus} --tmpdir \"\$TASK_TMP_DIR\" --force ${out_prefix}.mcool"
            : ""
        """
        mkdir -p "${tmp_base}"
        TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.grpzoom.XXXXXXXXXX)
        trap 'rm -rf "\$TASK_TMP_DIR"' EXIT

        ${merge_cmd}

        hictk zoomify \\
            --force \\
            --copy-base-resolution \\
            --tmpdir "\$TASK_TMP_DIR" \\
            ${out_prefix}.cool \\
            ${out_prefix}.mcool \\
            --resolutions ${res_space}

        ${hictk_bal_cmd}
        ${hic_cmd}

        hictk --version > ${software}.version.txt
        """
    } else {
        def merge_cmd = isSingleFile(coolers)
            ? "ln -sf \$(readlink -f ${coolers}) ${out_prefix}.cool"
            : "cooler merge ${out_prefix}.cool ${coolers}"
        def res_comma = bin_cfg.resolutions.join(',')
        def cooler_bal_opts = raw_balance_opts ? "--balance-args \"${raw_balance_opts}\"" : ""
        def cooler_bal_flag = do_balance ? "--balance ${cooler_bal_opts}" : ""
        """
        ${merge_cmd}

        cooler zoomify \\
            --nproc ${task.cpus} \\
            --out ${out_prefix}.mcool \\
            --resolutions ${res_comma} \\
            ${cooler_bal_flag} \\
            ${out_prefix}.cool

        ${hic_cmd}

        cooler --version > ${software}.version.txt
        """
    }
}
