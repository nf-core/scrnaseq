/* --    IMPORT LOCAL MODULES/SUBWORKFLOWS     -- */
include { ANNDATA_CONCAT        } from '../../../modules/nf-core/anndata/concat'
include { ANNDATA_CONVERT       } from '../../../modules/nf-core/anndata/convert'

workflow H5AD_CONVERSION {

    take:
    ch_h5ads
    samplesheet

    main:

    ch_versions = channel.empty()

    //
    // Concat all raw and unfiltered h5ad files
    //
    ch_concat_h5ad_input = ch_h5ads
        .map{ meta, file -> [ [id: 'combined', input_type: meta.input_type], file ]}
        .groupTuple()

    ANNDATA_CONCAT (
        ch_concat_h5ad_input,
        samplesheet
    )

    ch_h5ad_concat = ANNDATA_CONCAT.out.h5ad

    //
    // MODULE: Convert to RDS with AnndataR package
    //
    ANNDATA_CONVERT (
        ch_h5ads.mix(ch_h5ad_concat)
    )
    ch_versions = ch_versions.mix(ANNDATA_CONVERT.out.versions.first())

    emit:
    ch_versions
    h5ads = ch_h5ads
}
