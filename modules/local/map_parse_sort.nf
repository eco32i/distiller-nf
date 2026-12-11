include { getSoftwareName; getOutputDir; getCompressionSuffix } from './functions'

process MAP_PARSE_SORT {
    tag "library:${library} run:${run} chunk:${chunk}"
    label 'process_high'
    publishDir "${getOutputDir('mapped_parsed_sorted_chunks')}",
        mode: params.publish_dir_mode,
        enabled: (params.publish_intermediates ?: false).toString().toBoolean()

    input:
    tuple val(lib_key), val(library), val(run), val(chunk), path(fastq1), path(fastq2)
    tuple val(index_base), path(index_files)
    path(chrom_sizes)

    output:
    tuple val(lib_key), val(library), val(run), val(chunk),
        path("${library}.${run}.${params.input.genome.assembly_name}.${chunk}*.pairsam.${getCompressionSuffix(params.compression_format)}"), emit: output
    path "${library}.${run}.${params.input.genome.assembly_name}.${chunk}.bam", optional: true, emit: bam
    path "${library}.${run}.${params.input.genome.assembly_name}.${chunk}.fastp.json", optional: true, emit: fastp_json
    path "${library}.${run}.${params.input.genome.assembly_name}.${chunk}.fastp.html", optional: true, emit: fastp_html
    path "*.version.txt", emit: version

    script:
    def assembly_name = params.input.genome.assembly_name
    def suffix = getCompressionSuffix(params.compression_format)
    def software = getSoftwareName(task.process)

    def map_cfg = params['map'] ?: [:]
    def parse_cfg = params['parse'] ?: [:]
    def dedup_cfg = params['dedup'] ?: [:]

    def aligner = (map_cfg['aligner'] ?: 'bwa').toString().toLowerCase()
    def mapping_options = (map_cfg['mapping_options'] != null) ? map_cfg['mapping_options'].toString() : ''
    def trim_options = (map_cfg['trim_options'] != null) ? map_cfg['trim_options'].toString() : ''
    def parse_method = (parse_cfg['parse_method'] ?: 'parse').toString()

    boolean make_pairsam = (parse_cfg['make_pairsam'] != null ? parse_cfg['make_pairsam'] : false).toString().toBoolean()
    boolean keep_unparsed_bams = (parse_cfg['keep_unparsed_bams'] != null ? parse_cfg['keep_unparsed_bams'] : false).toString().toBoolean()
    def default_sharded = (params['default_sharded_dedup'] != null) ? params['default_sharded_dedup'] : false
    def default_nshards = (params['default_n_shards'] != null) ? params['default_n_shards'] : 16
    boolean sharded_dedup = (!make_pairsam) && (dedup_cfg['sharded'] != null ? dedup_cfg['sharded'] : default_sharded).toString().toBoolean()
    int n_shards = ((dedup_cfg['n_shards'] != null ? dedup_cfg['n_shards'] : default_nshards) as int)
    int max_mismatch = ((dedup_cfg['max_mismatch_bp'] != null ? dedup_cfg['max_mismatch_bp'] : 1) as int)
    int halo_bp = Math.max(50, 10 * Math.max(1, max_mismatch))

    def dropsam_flag = make_pairsam ? '' : '--drop-sam'
    def dropreadid_flag = (parse_cfg['drop_readid'] != null ? parse_cfg['drop_readid'] : false).toString().toBoolean() ? '--drop-readid' : ''
    def dropseq_flag = (parse_cfg['drop_seq'] != null ? parse_cfg['drop_seq'] : false).toString().toBoolean() ? '--drop-seq' : ''
    def parsing_options = (parse_cfg['parsing_options'] != null) ? parse_cfg['parsing_options'].toString() : ''

    // Partition task.cpus across fastp, aligner, and pairtools sort to avoid oversubscription
    int total_cpus = Math.max(1, task.cpus as int)
    int fastp_threads = trim_options ? Math.min(4, Math.max(1, total_cpus.intdiv(6))) : 0
    int sorting_threads = Math.max(1, Math.min(4, total_cpus.intdiv(4)))
    int align_threads = Math.max(1, total_cpus - sorting_threads - fastp_threads)

    def sort_memory = (map_cfg['sort_memory'] != null) ? map_cfg['sort_memory'].toString() : ''
    if (!sort_memory) {
        if (task.memory) {
            long mem_gb = Math.max(2L, (task.memory.toGiga() as long).intdiv(3))
            sort_memory = "${Math.min(24L, mem_gb)}G"
        } else {
            sort_memory = '4G'
        }
    }

    def tmp_base = task.ext?.tmpdir ?: '/tmp'
    def prefix = "${library}.${run}.${assembly_name}.${chunk}"

    def keep_unparsed_bams_command = keep_unparsed_bams
        ? "| tee >(samtools view -bS -@ 2 > ${prefix}.bam)"
        : ""

    def align_cmd = ''
    if (aligner == 'bwa-mem2') {
        align_cmd = trim_options
            ? "bwa-mem2 mem -p -t ${align_threads} ${mapping_options} -SP ${index_base} -"
            : "bwa-mem2 mem -t ${align_threads} ${mapping_options} -SP ${index_base} ${fastq1} ${fastq2}"
    } else if (aligner == 'minimap2') {
        def mm2_opts = mapping_options ?: '-ax sr'
        align_cmd = trim_options
            ? error("trim_options streaming with minimap2 interleaved stdin is unsupported; trim upstream or omit trim_options")
            : "minimap2 -t ${align_threads} ${mm2_opts} ${index_base} ${fastq1} ${fastq2}"
    } else if (aligner == 'bowtie2') {
        align_cmd = trim_options
            ? "bowtie2 -p ${align_threads} --reorder ${mapping_options} -x ${index_base} --interleaved -"
            : "bowtie2 -p ${align_threads} --reorder ${mapping_options} -x ${index_base} -1 ${fastq1} -2 ${fastq2}"
    } else if (aligner == 'chromap') {
        error "chromap --SAM output drops >1kb Hi-C pairing flags required by pairtools parse; use bwa-mem2, bwa, bowtie2, or minimap2"
    } else {
        align_cmd = trim_options
            ? "bwa mem -p -t ${align_threads} ${mapping_options} -SP ${index_base} -"
            : "bwa mem -t ${align_threads} ${mapping_options} -SP ${index_base} ${fastq1} ${fastq2}"
    }

    def fastp_json_flag = trim_options.contains('--json') ? '' : "--json ${prefix}.fastp.json"
    def fastp_html_flag = trim_options.contains('--html') ? '' : "--html ${prefix}.fastp.html"
    def full_map_cmd = trim_options
        ? """fastp -w ${fastp_threads} ${trim_options} \\
            ${fastp_json_flag} \\
            ${fastp_html_flag} \\
            -i ${fastq1} -I ${fastq2} --stdout \\
            | ${align_cmd} ${keep_unparsed_bams_command}"""
        : "${align_cmd} ${keep_unparsed_bams_command}"

    def sort_out_cmd = ''
    if (sharded_dedup) {
        sort_out_cmd = """pairtools sort --nproc ${sorting_threads} --memory ${sort_memory} --tmpdir "\$TASK_TMP_DIR" \\
            | split_pairs_bands --chrom-sizes ${chrom_sizes} --n-bands ${n_shards} --halo ${halo_bp} --prefix ${prefix} --suffix ${suffix}"""
    } else if (suffix == 'zst') {
        sort_out_cmd = """pairtools sort --nproc ${sorting_threads} --memory ${sort_memory} --tmpdir "\$TASK_TMP_DIR" \\
            --cmd-out "zstd -1 -c -T2" -o ${prefix}.pairsam.zst"""
    } else if (suffix == 'lz4') {
        sort_out_cmd = """pairtools sort --nproc ${sorting_threads} --memory ${sort_memory} --tmpdir "\$TASK_TMP_DIR" \\
            -o ${prefix}.pairsam.lz4"""
    } else {
        sort_out_cmd = """pairtools sort --nproc ${sorting_threads} --memory ${sort_memory} --tmpdir "\$TASK_TMP_DIR" \\
            --nproc-out ${Math.max(2, sorting_threads)} -o ${prefix}.pairsam.gz"""
    }

    """
    mkdir -p "${tmp_base}"
    TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.sort.XXXXXXXXXX)
    trap 'rm -rf "\$TASK_TMP_DIR"' EXIT

    ${full_map_cmd} \\
    | pairtools ${parse_method} ${dropsam_flag} ${dropreadid_flag} ${dropseq_flag} \\
        ${parsing_options} \\
        -c ${chrom_sizes} \\
    | ${sort_out_cmd}

    pairtools --version > ${software}.version.txt
    """
}
