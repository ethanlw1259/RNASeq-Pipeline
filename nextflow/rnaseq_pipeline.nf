#!/usr/bin/env nextflow

// Module INCLUDE statements
include { FASTQC } from './modules/fastqc.nf'


params {
    // Primary input
    input: Path
}

workflow {

    main:
    // Create input channel from a file path
    read_ch = channel.fromPath(params.input)

    // Call processes
    FASTQC(read_ch)

    publish:
    // Declare outputs to publish
    fastqc_zip = FASTQC.out.zip
    fastqc_html = FASTQC.out.html
}

output {
    fastqc_zip {
        path 'fastqc'
    }
    fastqc_html {
        path 'fastqc'
    }
}