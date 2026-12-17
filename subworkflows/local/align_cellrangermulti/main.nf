//
// Include modules
//
include { CELLRANGER_MKGTF                  } from "../../../modules/nf-core/cellranger/mkgtf/main.nf"
include { CELLRANGER_MKREF                  } from "../../../modules/nf-core/cellranger/mkref/main.nf"
include { CELLRANGER_MKVDJREF               } from "../../../modules/nf-core/cellranger/mkvdjref/main.nf"
include { CELLRANGER_MULTI                  } from "../../../modules/nf-core/cellranger/multi/main.nf"

// Define workflow to subset and index a genome region fasta file
workflow CELLRANGER_MULTI_ALIGN {
    take:
        ch_fasta
        ch_gtf
        ch_fastq
        cellranger_gex_index
        cellranger_vdj_index
        ch_multi_samplesheet

    main:
        //
        // TODO: Include checkers for cellranger multi parameter combinations. For example, when VDJ data is given, require VDJ ref. If FFPE, require frna probe sets, etc.
        //

        // since we merged all data as a meta, now we have a channel per sample, which
        // every item is a meta map for each data-type
        // now we can split it back for passing as input to the module
        def empty_fastq = file("$projectDir/assets/EMPTY", checkIfExists: true)

        ch_fastq
        .flatten()
        .map{ meta ->
            def meta_clone = meta.clone()
            def data_dict  = meta_clone.find{ entry -> entry.key == "${meta_clone.feature_type}" }
            def fastqs = data_dict?.value
            meta_clone.remove( data_dict?.key )
            [ meta_clone, fastqs ]
        }
        .branch {
            meta, fastq ->
                gex: meta.feature_type == "gex"
                    return [ meta, fastq ] // every sample has a GEX entry (empty if no GEX data), so it carries the sample meta
                vdj: meta.feature_type == "vdj"
                    return as_module_input( meta, fastq, empty_fastq )
                vdj_t: meta.feature_type == "vdj_t"
                    return as_module_input( meta, fastq, empty_fastq )
                vdj_t_gd: meta.feature_type == "vdj_t_gd"
                    return as_module_input( meta, fastq, empty_fastq )
                vdj_b: meta.feature_type == "vdj_b"
                    return as_module_input( meta, fastq, empty_fastq )
                ab: meta.feature_type == "ab"
                    if ((fastq == empty_fastq) || params.fb_reference) { // when empty, should not check for reference
                        return as_module_input( meta, fastq, empty_fastq )
                    } else {
                        error ("Antibody reference was not specified. Please provide a reference file for feature barcoding (e.g. antibody measurements).\nPlease refer to https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/inputs/cr-feature-ref-csv for more details.")
                    }
                beam: meta.feature_type == "beam"
                    return as_module_input( meta, fastq, empty_fastq )
                crispr: meta.feature_type == "crispr"
                    return as_module_input( meta, fastq, empty_fastq )
                cmo: meta.feature_type == "cmo"
                    return as_module_input( meta, fastq, empty_fastq )
        }
        .set { ch_grouped_fastq }

        // Assign other cellranger reference files
        ch_gex_frna_probeset      = params.gex_frna_probe_set            ? file(params.gex_frna_probe_set)            : []
        ch_gex_target_panel       = params.gex_target_panel              ? file(params.gex_target_panel)              : []
        ch_gex_cmo_set            = params.gex_cmo_set                   ? file(params.gex_cmo_set)                   : []
        ch_gex_barcodes           = params.gex_barcode_sample_assignment ? file(params.gex_barcode_sample_assignment) : []
        ch_fb_reference           = params.fb_reference                  ? file(params.fb_reference)                  : []
        ch_vdj_primer_index       = params.vdj_inner_enrichment_primers  ? file(params.vdj_inner_enrichment_primers)  : []
        ch_beam_antigen_panel_csv = [] // currently not implemented
        ch_beam_control_panel_csv = [] // currently not implemented

        // parse frna and barcode information
        if (ch_multi_samplesheet) {

            //
            // Here, we parse the received cellranger multi barcodes samplesheet.
            // It was already checked in PIPELINE_INITIALISATION, so here we only
            // split it to have one frna/cmo/ocm .csv for each sample.
            //
            // The selection of the GEX fastqs is because samples are always expected to have at least GEX data.
            // Then, using "combined" map, which means, the "additional barcode information" of each sample, we then,
            // parse it to generate the cmo / ocm /frna samplesheets to be used by each sample.
            //
            // Here, to guarantee it and take advantage of the "FIFO"-rule and are sure that the data used in the
            // module is from the same sample from the "normal" samplesheet. We have to use the .concat().groupTuple()
            // pipe instead of .join() because .join() outputs first the arrays that could be joined and afterwards
            // the ones with "remainders", thus, we would not ensure "FIFO" and the same order.
            //
            // To guarantee this, we can define two nf-tests, one having only one sample with CMO and another with two
            // samples using CMOs, even if wrongly/repeated, but just to guarantee FIFO is working.
            //

            // CMO
            ch_grouped_fastq.gex
            .map{ pair -> [pair[0].id] }
            .concat( split_barcodes_per_sample( ch_multi_samplesheet, 'cmo_ids', 'cmo_ids' ) )
            .groupTuple()
            .map { grp -> if ( grp.size() == 2 ) { grp[1] } else { [] } } // a correct tuple from snippet will have: [ sample, cmo.csv ]
            .set { ch_cmo_barcode_csv }

            // OCM
            ch_grouped_fastq.gex
            .map{ pair -> [pair[0].id] }
            .concat( split_barcodes_per_sample( ch_multi_samplesheet, 'ocm_ids', 'ocm_barcode_ids' ) )
            .groupTuple()
            .map { grp -> if ( grp.size() == 2 ) { grp[1] } else { [] } } // a correct tuple from snippet will have: [ sample, ocm.csv ]
            .set { ch_ocm_barcode_csv }

            // FRNA
            ch_grouped_fastq.gex
            .map{ pair -> [pair[0].id] }
            .concat( split_barcodes_per_sample( ch_multi_samplesheet, 'probe_barcode_ids', 'probe_barcode_ids' ) )
            .groupTuple()
            .map { grp -> if ( grp.size() == 2 ) { grp[1] } else { [] } } // a correct tuple from snippet will have: [ sample, frna.csv ]
            .set { ch_frna_sample_csv }

        } else {
            ch_cmo_barcode_csv = []
            ch_ocm_barcode_csv = []
            ch_frna_sample_csv = []
        }

        //
        // Prepare GTF
        //
        if ( !cellranger_gex_index || (!cellranger_vdj_index && !params.skip_cellrangermulti_vdjref) ) {

            // Filter GTF based on gene biotypes passed in params.modules
            CELLRANGER_MKGTF ( ch_gtf )

        }

        //
        // Prepare gex reference (Normal Ref)
        //
        if ( !cellranger_gex_index ) {

            // Validate that gex_reference_version is provided when required
            if ( params.gex_frna_probe_set && !params.gex_reference_version ) {
                error "Parameter 'gex_reference_version' is required when 'gex_frna_probe_set' is provided and 'cellranger_index' is not provided. The reference genome version must match the probeset reference."
            }

            // Validate that gex_reference_version matches the probeset reference genome
            if ( params.gex_frna_probe_set && params.gex_reference_version ) {
                def probeset_file = file(params.gex_frna_probe_set)
                def probeset_reference = null
                def done = false
                probeset_file.eachLine { line ->
                    if (done)
                        return
                    if (line.startsWith("#reference_genome=")) {
                        def ref_split = line.split("=")
                        if (ref_split.size() > 1) {
                            probeset_reference = ref_split[1].trim()
                        }
                    }
                }
                if ( probeset_reference != params.gex_reference_version ) {
                    error "Parameter 'gex_reference_version' (${params.gex_reference_version}) does not match the probeset reference genome (${probeset_reference}). Please ensure the reference genome version matches the probeset file."
                }
            }

            // Make reference genome
            def reference_name = params.gex_reference_version ?: "gex_reference_version"
            CELLRANGER_MKREF(
                ch_fasta,
                CELLRANGER_MKGTF.out.gtf,
                reference_name
            )
            ch_cellranger_gex_index = CELLRANGER_MKREF.out.reference.ifEmpty { [] }

        } else {
            ch_cellranger_gex_index = cellranger_gex_index
        }

        //
        // Prepare vdj reference (Special)
        //
        if ( !cellranger_vdj_index ) {

            if ( !params.skip_cellrangermulti_vdjref  ) { // if user uses cellranger multi but does not have VDJ data
                // Make reference genome
                CELLRANGER_MKVDJREF(
                    ch_fasta.map{ it -> it[1] },
                    CELLRANGER_MKGTF.out.gtf.map{ it -> it[1] },
                    [], // currently ignoring the 'seqs' option
                    "vdj_reference"
                )
                ch_cellranger_vdj_index = CELLRANGER_MKVDJREF.out.reference.ifEmpty { [] }
            } else {
                ch_cellranger_vdj_index = []
            }

        } else {
            ch_cellranger_vdj_index = cellranger_vdj_index
        }

        //
        // MODULE: cellranger multi
        //
        CELLRANGER_MULTI(
            ch_grouped_fastq.gex.map{ meta, _fastq -> meta },
            ch_grouped_fastq.gex.map{ meta, fastq -> as_module_input( meta, fastq, empty_fastq ) },
            ch_grouped_fastq.vdj,
            ch_grouped_fastq.ab,
            ch_grouped_fastq.beam,
            ch_grouped_fastq.cmo,
            ch_grouped_fastq.crispr,
            ch_cellranger_gex_index,
            ch_grouped_fastq.vdj_t,
            ch_grouped_fastq.vdj_t_gd,
            ch_grouped_fastq.vdj_b,
            ch_gex_frna_probeset,
            ch_gex_target_panel,
            ch_cellranger_vdj_index,
            ch_vdj_primer_index,
            ch_fb_reference,
            ch_beam_antigen_panel_csv,
            ch_beam_control_panel_csv,
            ch_gex_cmo_set,
            ch_cmo_barcode_csv,
            ch_gex_barcodes,
            ch_frna_sample_csv,
            ch_ocm_barcode_csv,
            params.skip_cellranger_renaming
        )

        //
        // Cellranger multi splits the results from each sample. So, a module execution will have: (1) a raw counts dir for all;
        // (2) a filtered counts dir PER sample; (3) a raw counts dir PER sample
        //
        // Thus, cellranger multi outputs data from all identified samples in a single channel, which will cause file collision.
        //
        // For the conversion, we should convert the resulting files of each sample, thus, now, we must parse the names
        // of the filtered 'per_sample_outs' of cellranger/multi on the split the channels raw / filtered.
        //

        // Split channels of raw and filtered to avoid file collision problems when loading the inputs in conversion modules.
        ch_matrices_filtered = parse_demultiplexed_output_channels( CELLRANGER_MULTI.out.outs, "filtered_feature_bc_matrix" )
        ch_matrices_raw      = parse_demultiplexed_output_channels( CELLRANGER_MULTI.out.outs, "raw_feature_bc_matrix"      )

    emit:
        cellrangermulti_out          = CELLRANGER_MULTI.out.outs
        cellrangermulti_mtx_raw      = ch_matrices_raw
        cellrangermulti_mtx_filtered = ch_matrices_filtered
}

// data types absent from a sample are passed as [ [:], [], [:] ], which the module omits from the multi config
def as_module_input(meta, fastq, empty_fastq) {
    return fastq == empty_fastq ? [ [:], [], [:] ] : [ meta, fastq, meta.options ]
}

def parse_demultiplexed_output_channels(in_ch, pattern) {
    def out_ch = in_ch
        .map { meta, mtx_files ->
            def desired_files = []
            mtx_files.each{ path -> if ( path.toString().contains("${pattern}") ) { desired_files.add( path ) } }
            [ meta, desired_files ]
        }                    // separate only desired files
        .transpose()         // transpose for handling one meta/file pair at a time
        .map { meta, mtx_files ->
            def meta_clone = meta.clone()
            meta_clone.input_type = pattern.contains('raw_') ? 'raw' : 'filtered' // add metadata for conversion workflow
            if ( mtx_files.toString().contains("per_sample_outs") ) {
                def demultiplexed_sample_id = mtx_files.toString().split('/per_sample_outs/')[1].split('/')[0]
                if ( demultiplexed_sample_id.toString() == meta.id) {
                    return null
                }
                meta_clone.id = demultiplexed_sample_id.toString()
            }
            [ meta_clone, mtx_files ]
        }                    // check if output is from demultiplexed sample, if yes, correct meta.id for proper conversion naming
        .filter{ item -> item != null } // remove nulls from previous step
        .groupTuple( by: 0 ) // group it back as one file collection per sample

    return out_ch
}

//
// Split the cellranger multi barcodes samplesheet into one .csv per sample with the given barcode column,
// in the format of the [samples] section of the cellranger multi config. Emits [ sample, csv ]
//
def split_barcodes_per_sample(barcodes_samplesheet, column, header) {
    return channel.fromPath(barcodes_samplesheet)
        .splitCsv(header: true, strip: true, quote: '"')
        .filter { row -> row[column] }
        .map { row ->
            // quote fields that contain a comma or a double quote
            def fields = [ row.multiplexed_sample_id, row[column], row.description ].collect { field ->
                field =~ /[",]/ ? '"' + field.replace('"', '""') + '"' : field
            }
            [ row.sample, fields.join(',') ]
        }
        .groupTuple()
        .collectFile { sample, lines -> [ "${column}_${sample}.csv", ([ "sample_id,${header},description" ] + lines).join('\n') + '\n' ] }
        .map { csv -> [ csv.baseName - "${column}_", csv ] } // the name starts with the column, so removing it leaves the sample
}
