include { getSoftwareName; getOutputDir; sraDownloadTruncateCmd; fastqDownloadTruncateCmd } from './functions'

process DOWNLOAD_TRUNCATE {
    tag "library:${library} run:${run}"
    label 'process_low'
    publishDir "${getOutputDir('processed_fastqs')}",
        mode: params.publish_dir_mode,
        enabled: params.getOrDefault('publish_intermediates', false).toString().toBoolean()

    input:
    tuple val(library), val(run), val(query1), val(query2)

    output:
    tuple val(library), val(run),
        path("${library}.${run}.*.1.fastq.gz"), path("${library}.${run}.*.2.fastq.gz"), emit: output
    path "*.version.txt", emit: version

    script:
    def software = getSoftwareName(task.process)
    def truncate_fastq_reads = params['input'].getOrDefault('truncate_fastq_reads', 0)
    def chunksize = params['map'].getOrDefault('chunksize', 0)
    def use_custom_split = params['map'].getOrDefault('use_custom_split', 'true').toString().toBoolean()
    int per_side_cpus = Math.max(1, (task.cpus as int).intdiv(2))

    if (query1.toString().startsWith('sra:')) {
        if (!((query2 == null) || (!query2.toBoolean()))) {
            error "Runs defined with SRA should only contain one line"
        }
        def sra_cmd = sraDownloadTruncateCmd(
            query1.toString(), library, run, truncate_fastq_reads, chunksize, task.cpus, use_custom_split
        )
        """
        ${sra_cmd}
        fastq-dump --version | head -n 2 > ${software}.version.txt || echo "sra-tools" > ${software}.version.txt
        """
    } else {
        def cmd1 = fastqDownloadTruncateCmd(
            query1, library, run, 1, truncate_fastq_reads, chunksize, per_side_cpus)
        def cmd2 = fastqDownloadTruncateCmd(
            query2, library, run, 2, truncate_fastq_reads, chunksize, per_side_cpus)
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
        wget --version | head -n 1 > ${software}.version.txt
        """
    }
}
