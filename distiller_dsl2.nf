#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

def helpMessage() {
    log.info"""
    Distiller (DSL2) - Modular Hi-C & Micro-C mapping, deduplication, and matrix pipeline.

    Usage:
      nextflow run distiller_dsl2.nf -params-file project.yml -profile fatnode
      nextflow run distiller_dsl2.nf -params-file project.yml -profile fatnode_docker
    """.stripIndent()
}

include { needsDownloading; checkLeftRightChunk } from './modules/local/functions'

include { DOWNLOAD_TRUNCATE as download_truncate_chunk_fastqs } from './modules/local/download_truncate'
include { LOCAL_TRUNCATE as local_truncate_chunk_fastqs }       from './modules/local/local_truncate'
include { FASTQC as fastqc }                                     from './modules/local/fastqc'
include { MAP_PARSE_SORT as map_parse_sort_chunks }              from './modules/local/map_parse_sort'
include { MERGE_DEDUP_SPLITBAM as merge_dedup_splitbam }         from './modules/local/merge_dedup_splitbam'
include { BIN_ZOOM as bin_zoom_library_pairs }                   from './modules/local/bin_zoom_library_pairs'
include { MERGE_ZOOM as merge_zoom_library_group_coolers }       from './modules/local/merge_zoom_library_group_coolers'
include { MERGE_STATS as merge_stats_libraries_into_groups }     from './modules/local/merge_stats_libraries_into_groups'
include { MULTIQC }                                              from './modules/local/multiqc/main.nf'

workflow DISTILLER {

    CHROM_SIZES = channel.value(file(params.input.genome.chrom_sizes_path, checkIfExists: true))

    Map raw_reads = params.input.raw_reads_paths
    Map lib_run_counts = raw_reads.collectEntries { lib, runs ->
        [(lib.toString()): runs.size()]
    }
    Set defined_libraries = raw_reads.keySet().collect { k -> k.toString() } as Set

    long chunksize = ((params.map?.chunksize ?: 0) as long)
    long truncate_reads = ((params.input?.truncate_fastq_reads ?: 0) as long)

    RUN_SOURCES = channel.fromList(
        raw_reads.collect { lib, runs ->
            runs.collect { run, paths ->
                def q1 = paths[0]
                def q2 = (paths.size() == 1) ? null : paths[1]
                def f1 = needsDownloading(q1) ? q1 : file(q1, checkIfExists: true)
                def f2 = (q2 && !needsDownloading(q2)) ? file(q2, checkIfExists: true) : q2
                return [lib.toString(), run.toString(), f1, f2]
            }
        }.sum()
    ).branch { item ->
        download_truncate: (needsDownloading(item[2]) || needsDownloading(item[3]))
        local_truncate:    (chunksize > 0L || truncate_reads > 0L)
        local_no_processing: true
    }

    /* Download or truncate/chunk input FASTQs */
    fastq_download_truncated = download_truncate_chunk_fastqs(RUN_SOURCES.download_truncate).output
    fastq_local_truncated    = local_truncate_chunk_fastqs(RUN_SOURCES.local_truncate).output

    CHUNKED_RUNS = fastq_download_truncated
        .mix(fastq_local_truncated)
        .map { lib, run, lefts, rights ->
            def l_list = (lefts instanceof List) ? lefts : [lefts]
            def r_list = (rights instanceof List) ? rights : [rights]
            if (l_list.size() != r_list.size()) {
                error "Mismatched R1/R2 chunk counts for ${lib}:${run}"
            }
            def pairs = [l_list, r_list].transpose().collect { pair ->
                def l_file = pair[0]
                def r_file = pair[1]
                def c_idx = checkLeftRightChunk(l_file, r_file)
                [run, c_idx, l_file, r_file]
            }
            return [groupKey(lib.toString(), lib_run_counts[lib.toString()]), lib.toString(), pairs]
        }

    UNCHUNKED_RUNS = RUN_SOURCES.local_no_processing
        .map { lib, run, f1, f2 ->
            return [groupKey(lib.toString(), lib_run_counts[lib.toString()]), lib.toString(), [[run, '0', f1, f2]]]
        }

    /* Per-library groupKey streaming unblocks merge_dedup as soon as each library finishes mapping */
    FASTQ = CHUNKED_RUNS
        .mix(UNCHUNKED_RUNS)
        .groupTuple(by: 0)
        .flatMap { _lib_rk, libs, run_pair_lists ->
            String lib = libs[0].toString()
            def all_chunks = run_pair_lists.sum()
            def lib_ck = groupKey(lib, all_chunks.size())
            return all_chunks.collect { r_tuple ->
                [lib_ck, lib, r_tuple[0], r_tuple[1], r_tuple[2], r_tuple[3]]
            }
        }

    /* Optional FastQC */
    ch_multiqc_files = channel.empty()
    if ((params.do_fastqc ?: false).toString().toBoolean()) {
        FQC = fastqc(
            FASTQ.flatMap { _lib_ck, lib, run, chunk, fq1, fq2 ->
                [[lib, run, chunk, 1, fq1], [lib, run, chunk, 2, fq2]]
            }
        )
        ch_multiqc_files = ch_multiqc_files.mix(FQC.zip)
    }

    /* Mapping, parsing, and sorting */
    String index_wildcard = (
        params.input.genome?.genome_index_wildcard_path
        ?: params.input.genome.bwa_index_wildcard_path
    ).toString()
    String index_base = index_wildcard
        .split('/')[-1]
        .replaceAll('\\*$', '')
        .replaceAll('\\.$', '')
    def index_matched_files = files(index_wildcard)
    if (!index_matched_files) {
        error "No genome index files matched wildcard: ${index_wildcard}"
    }
    GENOME_INDEX = channel.value([index_base, index_matched_files])

    MAPPED = map_parse_sort_chunks(FASTQ, GENOME_INDEX, CHROM_SIZES)
    ch_multiqc_files = ch_multiqc_files.mix(MAPPED.fastp_json)

    /* Merge sorted chunks & deduplicate per library */
    INPUT_DEDUP = MAPPED.output
        .map { lib_ck, lib, _run, _chunk, pairsams ->
            [lib_ck, lib, pairsams]
        }
        .groupTuple(by: 0)
        .map { _lib_ck, libs, pairsams_nested ->
            def flat_files = pairsams_nested.flatten()
            return [libs[0].toString(), (flat_files.size() == 1) ? flat_files[0] : flat_files]
        }

    PAIRS = merge_dedup_splitbam(INPUT_DEDUP, CHROM_SIZES)
    ch_multiqc_files = ch_multiqc_files.mix(PAIRS.stats.map { pair -> pair[1] })

    /* Bin pairs into single- and multi-resolution .cool / .mcool matrices */
    FILTERS = channel.fromList(params.bin.filters.collect { name, expr -> [name.toString(), expr?.toString() ?: ''] })
    INPUT_BIN = FILTERS
        .combine(PAIRS.output.map { v -> [v[0], v[1]] })
        .multiMap { f_name, f_expr, lib, pairs_path ->
            filter: [f_name, f_expr]
            pairs:  [lib, pairs_path]
        }
    COOLERS = bin_zoom_library_pairs(INPUT_BIN.filter, INPUT_BIN.pairs, CHROM_SIZES).output

    /* Optional library_groups merging */
    Map raw_lib_groups = (params.input?.library_groups instanceof Map) ? params.input.library_groups : [:]
    def active_groups = raw_lib_groups.collect { grp, libs ->
        def present_libs = (libs ?: []).collect { l -> l.toString() }.findAll { l -> defined_libraries.contains(l) }
        return [grp.toString(), present_libs]
    }.findAll { _grp, present_libs -> !present_libs.isEmpty() }

    if (!active_groups.isEmpty()) {
        LIBRARY_GROUPS = channel.fromList(active_groups)

        INPUT_COOLERS_MERGE = LIBRARY_GROUPS
            .combine(COOLERS)
            .filter { _grp, libs, lib, _filter_name, _single_clr, _multi_clr -> libs.contains(lib) }
            .map { grp, libs, _lib, filter_name, single_clr, _multi_clr ->
                [groupKey("${grp}___${filter_name}", libs.size()), grp, filter_name, single_clr]
            }
            .groupTuple(by: 0)
            .multiMap { _gk, grps, filters, coolers_list ->
                filter:  filters[0]
                coolers: [grps[0], (coolers_list.size() == 1) ? coolers_list[0] : coolers_list]
            }
        merge_zoom_library_group_coolers(INPUT_COOLERS_MERGE.filter, INPUT_COOLERS_MERGE.coolers)

        INPUT_STATS_MERGE = LIBRARY_GROUPS
            .combine(PAIRS.stats)
            .filter { _grp, libs, lib, _stats_file -> libs.contains(lib) }
            .map { grp, libs, _lib, stats_file ->
                [groupKey(grp, libs.size()), grp, stats_file]
            }
            .groupTuple(by: 0)
            .map { _gk, grps, stats_list ->
                [grps[0], (stats_list.size() == 1) ? stats_list[0] : stats_list]
            }
        STATS_MERGED = merge_stats_libraries_into_groups(INPUT_STATS_MERGE).output
        ch_multiqc_files = ch_multiqc_files.mix(STATS_MERGED.map { pair -> pair[1] })
    }

    /* MultiQC summary report */
    if ((params.do_multiqc != null ? params.do_multiqc : true).toString().toBoolean()) {
        MULTIQC(ch_multiqc_files.collect())
    }
}

workflow {
    if ((params.help ?: false).toString().toBoolean()) {
        helpMessage()
    } else {
        DISTILLER()
    }

    workflow.onComplete = {
        log.info "Distilled! (status: ${workflow.success ? 'SUCCESS' : 'FAILED'}, duration: ${workflow.duration})"
    }
}
