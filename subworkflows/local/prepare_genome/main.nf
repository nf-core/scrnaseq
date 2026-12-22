/*
 * Prepare reference FASTA and GTF for alignment (gunzip, filter to genome sequences, optional GTF source fix)
 */

include { GUNZIP as GUNZIP_FASTA              } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_GTF                } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_GFF                } from '../../../modules/nf-core/gunzip/main'
include { GFFREAD                             } from '../../../modules/nf-core/gffread/main'
include { CUSTOM_GTFFILTER as GTF_GENE_FILTER } from '../../../modules/nf-core/custom/gtffilter/main'
include { GAWK as GTF_SOURCE_FIX              } from '../../../modules/nf-core/gawk/main'

workflow PREPARE_GENOME {
    take:
    val_fasta           // Optional FASTA path
    val_gtf             // Optional GTF path, takes precedence over GFF
    val_gff             // Optional GFF path
    val_gtf_source_fix  // Rewrite spaces in the GTF source field

    main:
    ch_fasta = channel.value([])
    ch_gtf   = channel.value([])

    if (val_fasta) {
        fasta_file = file(val_fasta, checkIfExists: true)
        ch_fasta = channel.value([[id: fasta_file.baseName], fasta_file])

        if (fasta_file.extension == 'gz') {
            ch_fasta = GUNZIP_FASTA(ch_fasta).gunzip
        }
    }

    if (val_gtf) {
        gtf_file = file(val_gtf, checkIfExists: true)
        ch_gtf = channel.value([[id: gtf_file.baseName], gtf_file])

        if (gtf_file.extension == 'gz') {
            ch_gtf = GUNZIP_GTF(ch_gtf).gunzip
        }
    }
    else if (val_gff) {
        gff_file = file(val_gff, checkIfExists: true)
        ch_gff = channel.value([[id: gff_file.baseName], gff_file])

        if (gff_file.extension == 'gz') {
            ch_gff = GUNZIP_GFF(ch_gff).gunzip
        }

        GFFREAD(ch_gff, [])
        ch_gtf = GFFREAD.out.gtf
    }

    if (val_fasta && (val_gtf || val_gff)) {
        GTF_GENE_FILTER(
            ch_gtf,
            ch_fasta
        )
        ch_gtf = GTF_GENE_FILTER.out.gtf
    }

    if (val_gtf_source_fix && (val_gtf || val_gff)) {
        // iGenomes GTF annotations with spaces in the source column (e.g. NCBI GRCh38
        // "Curated Genomic") fail Cell Ranger 10 mkref. Opt-in per genome via
        // gtf_source_has_spaces in the genomes map; see usage docs.
        log.warn(
            "Using an iGenomes GTF with spaces in the source column. nf-core/scrnaseq will rewrite the GTF source field for " +
            "Cell Ranger compatibility, but we recommend current reference annotations for production runs. See " +
            "https://nf-co.re/scrnaseq/dev/docs/usage#reference-genome-options"
        )

        GTF_SOURCE_FIX(ch_gtf, [], false)
        ch_gtf = GTF_SOURCE_FIX.out.output
    }

    emit:
    fasta = ch_fasta // value: [ val(meta), path(fasta) ] or []
    gtf   = ch_gtf   // value: [ val(meta), path(gtf) ] or []
}
