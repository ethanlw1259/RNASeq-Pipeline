#!/usr/bin/env nextflow

process FASTQC {
    container "community.wave.seqera.io/library/fastqc:0.13.0--2c4c602b2f8488b1"

    //Input path to reads
    input:
    path reads

    //Output files
    output:
    path "${reads.simplename}_fastqc.zip", emit: zip
    path "${reads.simplename}_fastqc.html", emit: html

    //Script to run fastqc on single-end reads
    script:
    """
    fastqc ${reads}
    """

 }