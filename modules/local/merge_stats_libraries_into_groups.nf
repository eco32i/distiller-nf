include { getSoftwareName; getOutputDir; isSingleFile } from './functions'

process MERGE_STATS {
    tag "library_group:${library_group}"
    label 'process_low'
    publishDir "${getOutputDir('stats_library_group')}", mode: params.publish_dir_mode

    input:
    tuple val(library_group), path(stats)

    output:
    tuple val(library_group), path("${library_group}.${ASSEMBLY_NAME}.stats"), emit: output
    path "*.version.txt", emit: version

    script:
    ASSEMBLY_NAME = params['input'].genome.assembly_name
    def software = getSoftwareName(task.process)

    if (isSingleFile(stats)) {
        """
        cp -L ${stats} ${library_group}.${ASSEMBLY_NAME}.stats
        pairtools --version > ${software}.version.txt
        """
    } else {
        """
        pairtools stats --merge ${stats} -o ${library_group}.${ASSEMBLY_NAME}.stats
        pairtools --version > ${software}.version.txt
        """
    }
}
