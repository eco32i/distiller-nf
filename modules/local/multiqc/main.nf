include { getOutputDir } from '../functions'

process MULTIQC {
    label 'process_medium'
    publishDir "${getOutputDir('multiqc')}", mode: params.publish_dir_mode

    input:
    path multiqc_files

    output:
    path "*multiqc_report.html", emit: report
    path "*_data", emit: data
    path "*_plots", optional: true, emit: plots
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext?.args ?: ''
    """
    multiqc -f -o ./ ${args} .
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$( multiqc --version | sed -e "s/multiqc, version //g" )
    END_VERSIONS
    """
}
