include { getSoftwareName; getOutputDir } from './functions'

process FASTQC {
    tag "library:${library} run:${run} chunk:${chunk} side:${side}"
    label 'process_low'
    publishDir "${getOutputDir('fastqc')}", mode: params.publish_dir_mode

    input:
    tuple val(library), val(run), val(chunk), val(side), path(fastq)

    output:
    tuple val(library), val(run), val(chunk), val(side),
        path("${library}.${run}.${chunk}.${side}_fastqc.html"),
        path("${library}.${run}.${chunk}.${side}_fastqc.zip"), emit: output
    path "${library}.${run}.${chunk}.${side}_fastqc.zip", emit: zip
    path "*.version.txt", emit: version

    script:
    def software = getSoftwareName(task.process)
    def tmp_base = task.ext?.tmpdir ?: '/tmp'

    """
    mkdir -p "${tmp_base}"
    TASK_TMP_DIR=\$(mktemp -d -p "${tmp_base}" distiller.fastqc.XXXXXXXXXX)
    trap 'rm -rf "\$TASK_TMP_DIR"' EXIT
    ln -s "\$(readlink -f ${fastq})" "\$TASK_TMP_DIR/${library}.${run}.${chunk}.${side}.fastq.gz"
    fastqc --threads ${task.cpus} -o ./ -f fastq "\$TASK_TMP_DIR/${library}.${run}.${chunk}.${side}.fastq.gz"

    fastqc --version > ${software}.version.txt
    """
}
