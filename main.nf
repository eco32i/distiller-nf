#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { DISTILLER } from './distiller_dsl2.nf'

workflow {
    DISTILLER()
}
