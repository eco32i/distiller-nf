include { getSoftwareName; getOutputDir; fastqLocalTruncateChunkCmd } from './functions'

process LOCAL_TRUNCATE {
    tag "library:${library} run:${run}"
    label 'process_medium'
    publishDir "${getOutputDir('processed_fastqs')}",
        mode: params.publish_dir_mode,
        enabled: params.getOrDefault('publish_intermediates', false).toString().toBoolean()

    input:
    tuple val(library), val(run), path(fastq1), path(fastq2)

    output:
    tuple val(library), val(run),
        path("${library}.${run}.*.1.fastq.gz"), path("${library}.${run}.*.2.fastq.gz"), emit: output
    path "*.version.txt", emit: version

    script:
    def software = getSoftwareName(task.process)
    def truncate_fastq_reads = params['input'].get('truncate_fastq_reads', 0)
    def chunksize = params['map'].get('chunksize', 0)
    int per_side_cpus = Math.max(1, (task.cpus as int).intdiv(2))

    def cmd1 = fastqLocalTruncateChunkCmd(
        fastq1, library, run, 1, truncate_fastq_reads, chunksize, per_side_cpus)
    def cmd2 = fastqLocalTruncateChunkCmd(
        fastq2, library, run, 2, truncate_fastq_reads, chunksize, per_side_cpus)

    """
    (
        ${cmd1}
    ) &
    PID1=\$!
    (
        ${cmd2}
    ) &
    PID2=\$!
    wait \$PID1
    wait \$PID2

    if command -v igzip >/dev/null 2>&1; then
        igzip --version | head -n 1 > ${software}.version.txt
    else
        bgzip --version | head -n 1 > ${software}.version.txt
    fi
    """
}
