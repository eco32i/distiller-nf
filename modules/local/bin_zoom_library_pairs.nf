include {
    getSoftwareName;
    getOutputDir;
    getMinResolution;
    getPairFilterPipeCmd;
    shouldBalanceFilter;
    toHictkBalanceArgs
} from './functions'

process BIN_ZOOM {
    tag "library:${library} filter:${filter_name}"
    label 'process_high'
    publishDir "${getOutputDir('coolers_library')}", mode: params.publish_dir_mode

    input:
    tuple val(filter_name), val(filter_expr)
    tuple val(library), path(pairs_lib)
    path(chrom_sizes)

    output:
    tuple val(library), val(filter_name),
        path("${library}.${params.input.genome.assembly_name}.${filter_name}.${getMinResolution()}.cool"),
        path("${library}.${params.input.genome.assembly_name}.${filter_name}.${getMinResolution()}.mcool"), emit: output
    path "${library}.${params.input.genome.assembly_name}.${filter_name}.${getMinResolution()}.hic", optional: true, emit: hic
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
    boolean balance_libs = (bin_cfg['balance_libraries'] != null ? bin_cfg['balance_libraries'] : true).toString().toBoolean()
    do_balance = do_balance && balance_libs

    def raw_balance_opts = (bin_cfg['balance_options'] != null ? bin_cfg['balance_options'] : '').toString()
    def filter_cmd = getPairFilterPipeCmd(filter_expr?.toString() ?: '')
    def out_prefix = "${library}.${assembly_name}.${filter_name}.${min_res}"
    def tmp_base = task.ext?.tmpdir ?: '/tmp'

    def decomp_cmd = "if command -v igzip >/dev/null 2>&1; then igzip -cd ${pairs_lib}; else bgzip -cd -@ 4 ${pairs_lib}; fi"
    def hic_cmd = make_hic ? "hictk convert --force -t ${task.cpus} ${out_prefix}.mcool ${out_prefix}.hic" : ""

    if (engine == 'hictk') {
        def res_space = bin_cfg.resolutions.collect { r -> r as int }.sort().join(' ')
        def hictk_bal_args = toHictkBalanceArgs(raw_balance_opts)
        def hictk_bal_cmd = do_balance
            ? "hictk balance ice ${hictk_bal_args} --name weight --no-create-weight-link --in-memory -t ${task.cpus} --tmpdir \"\$TASK_TMP_DIR\" --force ${out_prefix}.mcool"
            : ""
        """
        mkdir -p "${tmp_base}"
        TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.bin.XXXXXXXXXX)
        trap 'rm -rf "\$TASK_TMP_DIR"' EXIT

        (${decomp_cmd}) ${filter_cmd} | hictk load \\
            -f 4dn \\
            --assume-sorted \\
            --assembly ${assembly_name} \\
            -c ${chrom_sizes} \\
            -b ${min_res} \\
            --tmpdir "\$TASK_TMP_DIR" \\
            --force \\
            - ${out_prefix}.cool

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
        def res_comma = bin_cfg.resolutions.join(',')
        def cooler_bal_opts = raw_balance_opts ? "--balance-args \"${raw_balance_opts}\"" : ""
        def cooler_bal_flag = do_balance ? "--balance ${cooler_bal_opts}" : ""
        """
        (${decomp_cmd}) ${filter_cmd} | cooler cload pairs \\
            -c1 2 -p1 3 -c2 4 -p2 5 \\
            --assembly ${assembly_name} \\
            ${chrom_sizes}:${min_res} - ${out_prefix}.cool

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
