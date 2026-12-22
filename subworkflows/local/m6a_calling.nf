//
// Calls m6A sites from C-to-T mutations and reverse transcription stops at DRACH motifs
//

/*
* MODULES
*/
include { M6A_CIMS            } from '../../modules/local/m6a/cims'
include { M6A_OFFSET          } from '../../modules/local/m6a/offset'
include { M6A_RESOLVE_OFFSETS } from '../../modules/local/m6a/resolve'
include { M6A_SITES           } from '../../modules/local/m6a/sites'
include { M6A_QC              } from '../../modules/local/m6a/qc'

workflow M6A_CALLING {
    take:
    bam_bai     // channel: [ val(meta), [ bam ], [ bai ] ]
    crosslinks  // channel: [ val(meta), [ bed ] ]
    fasta       // channel: [ fasta ]
    fai         // channel: [ fai ]
    offset_mode // val: auto, none or a whole number

    main:
    ch_versions = Channel.empty()

    /*
    * MODULE: Count C-to-T mutations and their coverage
    */
    M6A_CIMS (
        bam_bai,
        fasta,
        fai
    )
    ch_versions = ch_versions.mix(M6A_CIMS.out.versions)

    /*
    * MODULE: Measure the distance from the crosslinks to the C of DRACH motifs
    */
    M6A_OFFSET (
        crosslinks,
        fasta,
        fai
    )
    ch_versions = ch_versions.mix(M6A_OFFSET.out.versions)

    /*
    * MODULE: Choose the distance for each sample, looking at all samples of the run
    */
    M6A_RESOLVE_OFFSETS (
        M6A_OFFSET.out.profile.collect{ it[1] },
        offset_mode
    )
    ch_versions = ch_versions.mix(M6A_RESOLVE_OFFSETS.out.versions)

    /*
    * MODULE: Call sites from both signals
    */
    M6A_SITES (
        M6A_CIMS.out.table.join(crosslinks),
        M6A_RESOLVE_OFFSETS.out.offsets.collect(),
        fasta,
        fai
    )
    ch_versions = ch_versions.mix(M6A_SITES.out.versions)

    /*
    * MODULE: Summarise all samples for MultiQC
    */
    M6A_QC (
        M6A_CIMS.out.summary.collect{ it[1] },
        M6A_OFFSET.out.profile.collect{ it[1] },
        M6A_SITES.out.summary.collect{ it[1] }
    )
    ch_versions = ch_versions.mix(M6A_QC.out.versions)

    emit:
    bed      = M6A_SITES.out.bed   // channel: [ val(meta), [ bed ] ]
    table    = M6A_SITES.out.table // channel: [ val(meta), [ tsv ] ]
    mqc      = M6A_QC.out.mqc      // channel: [ tsv, json ]
    versions = ch_versions         // channel: [ versions.yml ]
}
