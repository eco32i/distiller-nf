include { getSoftwareName; getOutputDir; isSingleFile; getCompressionSuffix; getDecompressCmd } from './functions'

process MERGE_DEDUP_SPLITBAM {
    tag "library:${library}"
    label 'process_high'
    publishDir "${getOutputDir('pairs_library')}", mode: params.publish_dir_mode

    input:
    tuple val(library), path(run_pairsam)
    path(chrom_sizes)

    output:
    tuple val(library), path("${library}.${params.input.genome.assembly_name}.nodups.pairs.gz"), emit: output
    path "${library}.${params.input.genome.assembly_name}.dups.pairs.gz", emit: dups_pairs
    path "${library}.${params.input.genome.assembly_name}.unmapped.pairs.gz", emit: unmapped_pairs
    path "${library}.${params.input.genome.assembly_name}.nodups.pairs.gz.px2", optional: true, emit: px2
    path "${library}.${params.input.genome.assembly_name}.*.bam", optional: true, emit: bams
    tuple val(library), path("${library}.${params.input.genome.assembly_name}.dedup.stats"), emit: stats
    path "*.version.txt", emit: version

    script:
    def assembly_name = params.input.genome.assembly_name
    def software = getSoftwareName(task.process)
    def suffix = getCompressionSuffix(params.compression_format)
    def parse_cfg = params['parse'] ?: [:]
    def dedup_cfg = params['dedup'] ?: [:]

    def default_sharded = (params['default_sharded_dedup'] != null) ? params['default_sharded_dedup'] : false
    def default_nshards = (params['default_n_shards'] != null) ? params['default_n_shards'] : 16
    boolean make_pairsam = (parse_cfg['make_pairsam'] != null ? parse_cfg['make_pairsam'] : false).toString().toBoolean()
    boolean sharded_dedup = (!make_pairsam) && (dedup_cfg['sharded'] != null ? dedup_cfg['sharded'] : default_sharded).toString().toBoolean()
    boolean index_pairs = (dedup_cfg['index_pairs'] != null ? dedup_cfg['index_pairs'] : true).toString().toBoolean()
    boolean touch_empty_bams = (dedup_cfg['touch_empty_bams'] != null ? dedup_cfg['touch_empty_bams'] : false).toString().toBoolean()

    def dedup_options = (dedup_cfg['dedup_options'] != null) ? dedup_cfg['dedup_options'].toString() : ''
    def max_mismatch = (dedup_cfg['max_mismatch_bp'] != null) ? dedup_cfg['max_mismatch_bp'] : 1
    def tmp_base = task.ext?.tmpdir ?: '/tmp'

    int total_cpus = Math.max(1, task.cpus as int)
    int merge_threads = Math.max(2, total_cpus.intdiv(2))
    int out_threads = Math.max(2, total_cpus - merge_threads)
    def decomp_cmd = getDecompressCmd(suffix, merge_threads)

    def pairix_cmd = index_pairs ? "pairix ${library}.${assembly_name}.nodups.pairs.gz" : ""
    def empty_bam_cmd = touch_empty_bams ? """
        touch ${library}.${assembly_name}.unmapped.bam
        touch ${library}.${assembly_name}.nodups.bam
        touch ${library}.${assembly_name}.dups.bam
    """ : ""

    if (sharded_dedup) {
        int n_shards = ((dedup_cfg['n_shards'] != null ? dedup_cfg['n_shards'] : default_nshards) as int)
        int halo_bp = Math.max(50, 10 * Math.max(1, max_mismatch as int))
        int parallel_jobs = Math.max(1, total_cpus)
        """
        mkdir -p "${tmp_base}"
        export TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.dedup.XXXXXXXXXX)
        trap 'rm -rf "\$TASK_TMP_DIR"' EXIT

        split_pairs_bands --chrom-sizes ${chrom_sizes} --n-bands ${n_shards} --halo ${halo_bp} --prefix _dedup --manifest-only

        parallel -j ${parallel_jobs} --colsep '\\t' \\
            'bash -c '"'"'dedup_band_worker "\$1" "\$2" "\$3" "\$4" "\$5" "\$6" "\$TASK_TMP_DIR" "\$7" *.band_"\$1".pairsam."\$5"'"'"' _ {1} {2} {3} {4} "${suffix}" "${max_mismatch}" "${dedup_options}"' \\
            :::: _dedup.bands.tsv

        bgzf_cat ${library}.${assembly_name}.nodups.pairs.gz band_*.nodups.pairs.gz
        bgzf_cat ${library}.${assembly_name}.dups.pairs.gz band_*.dups.pairs.gz
        bgzf_cat ${library}.${assembly_name}.unmapped.pairs.gz band_*.unmapped.pairs.gz
        pairtools stats --merge band_*.dedup.stats -o ${library}.${assembly_name}.dedup.stats
        rm -f band_*.pairs.gz band_*.dedup.stats

        ${empty_bam_cmd}
        ${pairix_cmd}
        pairtools --version > ${software}.version.txt
        """
    } else {
        def merge_cmd_in = (suffix == 'zst') ? "--cmd-in 'zstd -cd'" : (suffix == 'gz' ? "--nproc-in 2" : "")
        def merge_command = isSingleFile(run_pairsam)
            ? "${decomp_cmd} ${run_pairsam}"
            : "pairtools merge ${run_pairsam} --max-nmerge 64 --nproc ${merge_threads} --memory 4G ${merge_cmd_in} --tmpdir \"\$TASK_TMP_DIR\""

        if (make_pairsam) {
            """
            mkdir -p "${tmp_base}"
            TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.dedup.XXXXXXXXXX)
            trap 'rm -rf "\$TASK_TMP_DIR"' EXIT

            ${merge_command} | pairtools dedup ${dedup_options} \\
                --max-mismatch ${max_mismatch} \\
                --mark-dups \\
                --output \\
                    >( pairtools split --nproc-out 4 \\
                        --output-pairs ${library}.${assembly_name}.nodups.pairs.gz \\
                        --output-sam ${library}.${assembly_name}.nodups.bam \\
                     ) \\
                --output-unmapped \\
                    >( pairtools split --nproc-out 2 \\
                        --output-pairs ${library}.${assembly_name}.unmapped.pairs.gz \\
                        --output-sam ${library}.${assembly_name}.unmapped.bam \\
                     ) \\
                --output-dups \\
                    >( pairtools split --nproc-out 2 \\
                        --output-pairs ${library}.${assembly_name}.dups.pairs.gz \\
                        --output-sam ${library}.${assembly_name}.dups.bam \\
                     ) \\
                --output-stats ${library}.${assembly_name}.dedup.stats \\
                | cat

            ${pairix_cmd}
            pairtools --version > ${software}.version.txt
            """
        } else {
            """
            mkdir -p "${tmp_base}"
            TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.dedup.XXXXXXXXXX)
            trap 'rm -rf "\$TASK_TMP_DIR"' EXIT

            ${merge_command} | pairtools dedup ${dedup_options} \\
                --max-mismatch ${max_mismatch} \\
                --mark-dups \\
                --nproc-out ${out_threads} \\
                --output ${library}.${assembly_name}.nodups.pairs.gz \\
                --output-unmapped ${library}.${assembly_name}.unmapped.pairs.gz \\
                --output-dups ${library}.${assembly_name}.dups.pairs.gz \\
                --output-stats ${library}.${assembly_name}.dedup.stats \\
                | cat

            ${empty_bam_cmd}
            ${pairix_cmd}
            pairtools --version > ${software}.version.txt
            """
        }
    }
}
