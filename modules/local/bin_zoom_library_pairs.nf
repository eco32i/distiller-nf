include {
    getSoftwareName;
    getOutputDir;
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
        path("${library}.${ASSEMBLY_NAME}.${filter_name}.${MIN_RES}.cool"),
        path("${library}.${ASSEMBLY_NAME}.${filter_name}.${MIN_RES}.mcool"), emit: output
    path "${library}.${ASSEMBLY_NAME}.${filter_name}.${MIN_RES}.hic", optional: true, emit: hic
    path "*.version.txt", emit: version

    script:
    MIN_RES = params['bin'].resolutions.collect { it as int }.min()
    ASSEMBLY_NAME = params['input'].genome.assembly_name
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
    def out_prefix = "${library}.${ASSEMBLY_NAME}.${filter_name}.${MIN_RES}"
    def tmp_base = task.ext?.tmpdir ?: '/tmp'

    def decomp_cmd = "if command -v igzip >/dev/null 2>&1; then igzip -cd ${pairs_lib}; else bgzip -cd -@ 4 ${pairs_lib}; fi"
    def hic_cmd = make_hic ? "hictk convert --force -t ${task.cpus} ${out_prefix}.mcool ${out_prefix}.hic" : ""

    if (engine == 'hictk') {
        def res_space = bin_cfg.resolutions.collect { it as int }.sort().join(' ')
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
            --assembly ${ASSEMBLY_NAME} \\
            -c ${chrom_sizes} \\
            -b ${MIN_RES} \\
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
            --assembly ${ASSEMBLY_NAME} \\
            ${chrom_sizes}:${MIN_RES} - ${out_prefix}.cool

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
