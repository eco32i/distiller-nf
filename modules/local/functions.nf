/*
 * Shared helper functions for distiller-nf (DSL2)
 */

String getCompressionSuffix(fmt) {
    def norm = fmt?.toString()?.toLowerCase() ?: 'gz'
    if (norm == 'lz4') {
        return 'lz4'
    }
    if (norm == 'zst' || norm == 'zstd') {
        return 'zst'
    }
    return 'gz'
}

String getDecompressCmd(fmt, int threads = 4) {
    def sfx = getCompressionSuffix(fmt)
    if (sfx == 'lz4') {
        return 'lz4c -cd'
    }
    if (sfx == 'zst') {
        return 'zstd -cd'
    }
    return "sh -c 'if command -v igzip >/dev/null 2>&1; then exec igzip -cd \"\$1\"; else exec bgzip -cd -@ ${Math.max(1, threads)} \"\$1\"; fi' _"
}

String getFastGzDecompressPipe() {
    return 'if command -v igzip >/dev/null 2>&1; then igzip -cd; else bgzip -cd -@ 4; fi'
}

int getMinResolution() {
    return params.bin.resolutions.collect { r -> r as int }.min()
}

boolean isSingleFile(object) {
    return (object instanceof java.nio.file.Path) || (object instanceof File)
}

String getOutputDir(output_type) {
    def dirs = params.output?.dirs ?: [:]
    def rel = (dirs[output_type] != null) ? dirs[output_type] : "results/${output_type}"
    return new File(rel.toString()).getCanonicalPath()
}

Boolean needsDownloading(query) {
    return (
        (query instanceof CharSequence) && (
            query.toString().startsWith('sra:')
            || query.toString().startsWith('http://')
            || query.toString().startsWith('https://')
            || query.toString().startsWith('ftp://')
        )
    )
}

String checkLeftRightChunk(left_chunk_fname, right_chunk_fname) {
    def left_tokens = left_chunk_fname.toString().tokenize('.')
    def right_tokens = right_chunk_fname.toString().tokenize('.')
    def left_chunk_idx = left_tokens[-4]
    def right_chunk_idx = right_tokens[-4]
    def leftness_of_chunk = left_tokens[-3]
    def rightness_of_chunk = right_tokens[-3]
    if (leftness_of_chunk == rightness_of_chunk) {
        error 'Sidedness suffix of LEFT and RIGHT sides of fastq chunks should DIFFER!'
    }
    if (left_chunk_idx != right_chunk_idx) {
        error 'Chunk index of LEFT and RIGHT sides of fastq chunks should be IDENTICAL!'
    }
    return left_chunk_idx
}

/*
 * Fast filter expression translator:
 * Uses compiled gawk O(1) column check for common `(mapq1>=X) and (mapq2>=Y)` filters,
 * falling back to `pairtools select` for arbitrary Python expressions.
 */
String getPairFilterPipeCmd(String filter_expr) {
    if (!filter_expr || filter_expr.trim().isEmpty()) {
        return ''
    }
    def expr = filter_expr.trim()
    def m = (expr =~ /^\(?\s*mapq1\s*>=\s*(\d+)\s*\)?\s+and\s+\(?\s*mapq2\s*>=\s*(\d+)\s*\)?$/)
    if (m.matches()) {
        def mq1 = m[0][1]
        def mq2 = m[0][2]
        return """| gawk -F'\\t' 'BEGIN{c1=9;c2=10} /^#/{if(/^#columns:/){n=split(\$0,a,/[ \\t]+/); for(i=2;i<=n;i++){if(a[i]=="mapq1")c1=i-1; if(a[i]=="mapq2")c2=i-1}}; print; next} (\$c1+0>=${mq1}) && (\$c2+0>=${mq2})'"""
    }
    return "| pairtools select '${filter_expr}'"
}

/*
 * Determine whether a given filter should run ICE balancing
 */
boolean shouldBalanceFilter(String filter_name, Map bin_params, boolean default_balance = true) {
    boolean global_bal = (bin_params['balance'] != null ? bin_params['balance'] : default_balance).toString().toBoolean()
    if (!global_bal) {
        return false
    }
    def bf = bin_params['balance_filters']
    if (bf != null && (bf instanceof Collection)) {
        return bf.collect { f -> f.toString() }.contains(filter_name.toString())
    }
    return true
}

/*
 * Translate cooler `balance_options` string (e.g. '--mad-max 100 --cis-only')
 * to equivalent `hictk balance ice` CLI options.
 */
String toHictkBalanceArgs(String balance_options) {
    def init_state = [mode: 'gw', skip_next: false, out: []]
    if (!balance_options || balance_options.trim().isEmpty()) {
        return "--mode gw"
    }
    def tokens = balance_options.trim().split(/\s+/) as List
    def indexed = (0..<tokens.size()).collect { idx -> [idx, tokens[idx]] }
    def final_state = indexed.inject(init_state) { acc, pair ->
        int idx = pair[0] as int
        String t = pair[1].toString()
        if (acc.skip_next) {
            return [mode: acc.mode, skip_next: false, out: acc.out]
        }
        if (t == '--cis-only') {
            return [mode: 'cis', skip_next: false, out: acc.out]
        }
        if (t == '--trans-only') {
            return [mode: 'trans', skip_next: false, out: acc.out]
        }
        if (t == '--tol' && (idx + 1) < tokens.size()) {
            return [mode: acc.mode, skip_next: true, out: acc.out + ['--tolerance', tokens[idx + 1].toString()]]
        }
        if (t.startsWith('--tol=')) {
            return [mode: acc.mode, skip_next: false, out: acc.out + ['--tolerance=' + t.substring(6)]]
        }
        return [mode: acc.mode, skip_next: false, out: acc.out + [t]]
    }
    return (["--mode ${final_state.mode}"] + final_state.out).join(' ')
}

/*
 * Download, truncate, and parallel-chunk FASTQ helpers
 */
String fastGzCompressFilter(int threads) {
    int t = Math.max(1, threads)
    return "if command -v igzip >/dev/null 2>&1; then igzip -1 -c -T ${t}; else bgzip -l 1 -c -@ ${t}; fi"
}

String fastGzDecompressFile(path) {
    return "if command -v igzip >/dev/null 2>&1; then igzip -cd ${path}; else bgzip -cd -@ 2 ${path}; fi"
}

def fastqDumpCmd(file_or_srr, library, run, long srr_start, long srr_end, int threads, boolean use_custom_split) {
    def srr_start_flag = (srr_start == 0L) ? '' : (" --minSpotId ${srr_start}")
    def srr_end_flag = (srr_end == -1L) ? '' : (" --maxSpotId ${srr_end}")
    int comp_threads = Math.max(1, (threads - 2).intdiv(2))

    if (srr_start == 0L && srr_end == -1L) {
        int fq_threads = Math.max(1, Math.min(8, threads))
        return """
            if command -v fasterq-dump >/dev/null 2>&1; then
                fasterq-dump ${file_or_srr} --split-files --threads ${fq_threads} -O ./ -t ./
                (${fastGzCompressFilter(comp_threads)} < *_1.fastq > ${library}.${run}.1.fastq.gz && rm -f *_1.fastq) &
                (${fastGzCompressFilter(comp_threads)} < *_2.fastq > ${library}.${run}.2.fastq.gz && rm -f *_2.fastq) &
                wait
            else
                fastq-dump ${file_or_srr} -Z --split-spot \\
                    | pyfilesplit --lines 4 \\
                        >(${fastGzCompressFilter(comp_threads)} > ${library}.${run}.1.fastq.gz) \\
                        >(${fastGzCompressFilter(comp_threads)} > ${library}.${run}.2.fastq.gz) \\
                    | cat
            fi
        """
    }

    if (use_custom_split) {
        return """
            fastq-dump ${file_or_srr} -Z --split-spot ${srr_start_flag} ${srr_end_flag} \\
                | pyfilesplit --lines 4 \\
                    >(${fastGzCompressFilter(comp_threads)} > ${library}.${run}.1.fastq.gz) \\
                    >(${fastGzCompressFilter(comp_threads)} > ${library}.${run}.2.fastq.gz) \\
                | cat
        """
    } else {
        return """
            fastq-dump ${file_or_srr} --gzip --split-spot --split-3 ${srr_start_flag} ${srr_end_flag}
            mv *_1.fastq.gz ${library}.${run}.1.fastq.gz
            mv *_2.fastq.gz ${library}.${run}.2.fastq.gz
        """
    }
}

def sraDownloadTruncateCmd(sra_query, library, run, truncate_fastq_reads, chunksize, threads, use_custom_split) {
    def cmd = ''
    def srr = (sra_query =~ /(?:SRR|ERR|DRR)\d+/)[0]

    long srr_start = 0L
    long srr_end = -1L
    long trunc = (truncate_fastq_reads ?: 0) as long
    long csize = (chunksize ?: 0) as long
    int n_cpus = (threads ?: 1) as int

    if (sra_query.contains('start=')) {
        srr_start = ((sra_query =~ /start=(\d+)/)[0][1]) as long
    }
    if (trunc > 0L) {
        srr_end = srr_start + trunc
    } else if (sra_query.contains('end=')) {
        srr_end = ((sra_query =~ /end=(\d+)/)[0][1]) as long
    }

    if ((srr_start > 0L) || (srr_end != -1L)) {
        cmd = """
            ${fastqDumpCmd(srr, library, run, srr_start, srr_end, n_cpus, use_custom_split as boolean)}
            if [ -d ./ncbi ]; then rm -Rf ./ncbi; fi
        """
    } else {
        cmd = """
            URL=\$(srapath ${srr} 2>/dev/null || true)
            if [ -n "\$URL" ] && wget --spider "\$URL" 2>/dev/null; then
                wget "\$URL" -qO ${srr}.sra
                ${fastqDumpCmd(srr + '.sra', library, run, 0L, -1L, n_cpus, use_custom_split as boolean)}
                rm -f ${srr}.sra
            else
                ${fastqDumpCmd(srr, library, run, 0L, -1L, n_cpus, use_custom_split as boolean)}
                if [ -d ./ncbi ]; then rm -Rf ./ncbi; fi
            fi
        """
    }

    long chunk_lines = 4L * csize
    int side_threads = Math.max(1, n_cpus.intdiv(2))
    if ((trunc == 0L) && (chunk_lines > 0L)) {
        cmd += """
            (${fastGzDecompressFile("${library}.${run}.1.fastq.gz")} | \\
                split -l ${chunk_lines} -a 3 --numeric-suffixes=1 \\
                --filter '${fastGzCompressFilter(side_threads)} > \$FILE.1.fastq.gz' - \\
                ${library}.${run}. && rm -f ${library}.${run}.1.fastq.gz) &
            (${fastGzDecompressFile("${library}.${run}.2.fastq.gz")} | \\
                split -l ${chunk_lines} -a 3 --numeric-suffixes=1 \\
                --filter '${fastGzCompressFilter(side_threads)} > \$FILE.2.fastq.gz' - \\
                ${library}.${run}. && rm -f ${library}.${run}.2.fastq.gz) &
            wait
        """
    } else {
        cmd += """
            mv ${library}.${run}.1.fastq.gz ${library}.${run}.0.1.fastq.gz
            mv ${library}.${run}.2.fastq.gz ${library}.${run}.0.2.fastq.gz
        """
    }
    return cmd
}

String fastqDownloadTruncateCmd(query, library, run, side, truncate_fastq_reads, chunksize, threads) {
    long truncate_lines = 4L * ((truncate_fastq_reads ?: 0) as long)
    long chunk_lines = 4L * ((chunksize ?: 0) as long)
    int comp_threads = Math.max(1, ((threads ?: 2) as int).intdiv(2))

    if (truncate_lines > 0L) {
        return """
            set +o pipefail
            wget -q "${query}" -O - | gunzip -cd | head -n ${truncate_lines} \\
                | ${fastGzCompressFilter(comp_threads)} > ${library}.${run}.0.${side}.fastq.gz
            set -o pipefail
        """
    } else if (chunk_lines > 0L) {
        return """
            wget -q "${query}" -O - | gunzip -cd \\
                | split -l ${chunk_lines} -a 3 --numeric-suffixes=1 \\
                --filter '${fastGzCompressFilter(comp_threads)} > \$FILE.${side}.fastq.gz' - \\
                ${library}.${run}.
        """
    } else {
        return "wget -q \"${query}\" -O ${library}.${run}.0.${side}.fastq.gz"
    }
}

String fastqLocalTruncateChunkCmd(path, library, run, side, truncate_fastq_reads, chunksize, threads) {
    long truncate_lines = 4L * ((truncate_fastq_reads ?: 0) as long)
    long chunk_lines = 4L * ((chunksize ?: 0) as long)
    int comp_threads = Math.max(1, ((threads ?: 2) as int) - 1)

    if (truncate_lines > 0L) {
        return """
            set +o pipefail
            (${fastGzDecompressFile(path)}) | head -n ${truncate_lines} \\
                | ${fastGzCompressFilter(comp_threads)} > ${library}.${run}.0.${side}.fastq.gz
            set -o pipefail
        """
    } else if (chunk_lines > 0L) {
        return """
            (${fastGzDecompressFile(path)}) | \\
                split -l ${chunk_lines} -a 3 --numeric-suffixes=1 \\
                --filter '${fastGzCompressFilter(comp_threads)} > \$FILE.${side}.fastq.gz' - \\
                ${library}.${run}.
        """
    } else {
        return "ln -sf \$(readlink -f ${path}) ${library}.${run}.0.${side}.fastq.gz"
    }
}

String getSoftwareName(task_process) {
    return task_process.tokenize(':')[-1].tokenize('_')[0].toLowerCase()
}
