# nf-core/scrnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v4.2.0 - [unreleased<!-- TODO nf-core: replace with date on release -->]

### Features

- Reject parameters that do not apply to the selected aligner, warn when `--txp2gene` is unused, and leave `skip_*` flags unaffected ([#490](https://github.com/nf-core/scrnaseq/issues/490); [#657](https://github.com/nf-core/scrnaseq/pull/657)).
- Extend `--save_align_intermeds false` to omit Simpleaf collated RAD files from published results ([#178](https://github.com/nf-core/scrnaseq/issues/178)).
- Add the `--gff` parameter to allow the user to specify a GFF file as a reference (instead of a GTF file) ([#451](https://github.com/nf-core/scrnaseq/pull/451))
- Allow multiple custom barcode whitelist files with `--barcode_whitelist`, supplied as a comma-separated list ([#590](https://github.com/nf-core/scrnaseq/pull/590)).
- Support STARsolo Smart-seq input through `--manifest`, a tab-separated file listing read 1, read 2, and cell ID for each cell ([#590](https://github.com/nf-core/scrnaseq/pull/590)).
- Add the Singleron `GEXSCOPE-V2` protocol for STARsolo (`--protocol GEXSCOPE-V2`), with Singleron's barcode whitelists bundled ([#627](https://github.com/nf-core/scrnaseq/pull/627)).
- Add json schema validation for `cellrangerarc` aligner ([#584](https://github.com/nf-core/scrnaseq/pull/584)).
- Add `vdj_t`, `vdj_t_gd` and `vdj_b` samplesheet `feature_type` values for `cellrangermulti`, so T cell (alpha/beta), T cell (gamma/delta) and B cell V(D)J libraries of the same sample are passed to Cell Ranger as separate `VDJ-T`, `VDJ-T-GD` and `VDJ-B` libraries. `vdj_t_gd` requires `--vdj_inner_enrichment_primers`, and a sample cannot combine `vdj` with the chain-specific types ([#595](https://github.com/nf-core/scrnaseq/pull/595))

### Chore

- Update nf-core modules, including Cell Ranger, Kallisto/bustools, Simpleaf and STARsolo, and apply the upstream FASTQ staging and Cell Ranger error-handling updates ([#665](https://github.com/nf-core/scrnaseq/pull/665)).
- Pass pipeline parameters explicitly from `main.nf` into `NFCORE_SCRNASEQ` and `SCRNASEQ` instead of accessing `params` directly in `workflows/scrnaseq.nf` ([#661](https://github.com/nf-core/scrnaseq/issues/661)).
- Remove obsolete resource and validation parameters from test profiles and use the existing `process.resourceLimits` settings. Upgrade `nf-schema` to `3.1.0`, `nft-utils` to `2.0.1`, and `nf-slack` to `0.5.1` ([#654](https://github.com/nf-core/scrnaseq/issues/654)).
- Replace local `h5ad_conversion` subworkflow with `h5ad_concat_convert_anndata` subworkflow from nf-core ([#648](https://github.com/nf-core/scrnaseq/pull/648)).
- Move protocol lookup from `Utils.groovy` to a native Nextflow function ([#652](https://github.com/nf-core/scrnaseq/pull/652)).
- Remove unused pipeline-level scripts `generate_lib_csv.py`, `postprocessing.r` and `t2g.py` ([#639](https://github.com/nf-core/scrnaseq/issues/639)).
- Update the local `prepare_genome` subworkflow to nf-core conventions, document its interface in `meta.yml`, and add nf-tests for compressed references and optional inputs ([#641](https://github.com/nf-core/scrnaseq/pull/641)).
- Replace local `concat_h5ad` module with `anndata/concat` module from nf-core ([#636](https://github.com/nf-core/scrnaseq/pull/636)).
- Replace local `mtx_to_h5ad` module with `custom/mtx2h5ad` module from nf-core ([#614](https://github.com/nf-core/scrnaseq/pull/614)).
- Remove the unused Kallisto Python template left over from the local `mtx_to_h5ad` module.
- Replace the local Kallisto subworkflow with `nf-core/fastq_quant_kallistobustools` and add a pipeline test for `--kb_workflow nac`. [#610](https://github.com/nf-core/scrnaseq/pull/610)
- Replace the local STARsolo alignment module with the maintained nf-core `star/starsolo` module ([#590](https://github.com/nf-core/scrnaseq/pull/590)).
- Bump the `nf-schema` plugin from `2.5.1` to `2.8.0`, so that `pattern` validation of samplesheet paths on proxy filesystems (e.g. `lamin://`) is retried against the resolved real path, and require Nextflow `26.04.9` or later to include the latest 26.04 bugfixes (see [nf-schema#217](https://github.com/nextflow-io/nf-schema/issues/217); [#573](https://github.com/nf-core/scrnaseq/pull/573))
- Remove orphaned `GFFREAD_TRANSCRIPTOME` local module (unused since simpleaf replaced Salmon index building in 2022) ([#565](https://github.com/nf-core/scrnaseq/pull/565))
- Replace the local `GTF_GENE_FILTER` module with the shared nf-core `custom/gtffilter` module ([#465](https://github.com/nf-core/scrnaseq/issues/465))
- Update `kallistobustools` from nf-core and replace local `anndata/convert` for an nf-core module ([#465](https://github.com/nf-core/scrnaseq/pull/583))
- Update `cellranger` nf-core modules (`count`, `mkgtf`, `mkref`, `mkvdjref`, `multi`) to Cell Ranger 10.1.0, adapting the `cellranger/multi` call to its new per-library options interface ([#596](https://github.com/nf-core/scrnaseq/pull/596))
- Document how to pass additional `kb count` options through `ext.args` in a custom configuration, with an example in the Kallisto/bustools usage section ([#167](https://github.com/nf-core/scrnaseq/issues/167)).
- Document how to disable intron counting for Cell Ranger count and preserve the pipeline arguments ([#475](https://github.com/nf-core/scrnaseq/issues/475)).
- Document usage with multiple `probe_barcode_id` ([#618](https://github.com/nf-core/scrnaseq/pull/618)).
- Replace the local `PARSE_CELLRANGERMULTI_SAMPLESHEET` module and its `bin/check_cellrangermulti.py` script with channel operators in the `align_cellrangermulti` subworkflow ([#640](https://github.com/nf-core/scrnaseq/pull/640)).

### Fixes

- Fix the input file name collision with `--aligner` `star`, `kallisto` or `simpleaf` when a sample has FASTQ files with the same name from different sequencing runs [#623](https://github.com/nf-core/scrnaseq/issues/623).
- Update the `custom/mtx2h5ad` module to standardize annotations across aligners ([#655](https://github.com/nf-core/scrnaseq/pull/655)).
- Update the `cellranger/multi` module to preserve `_R1_` tokens in sample names when validating paired FASTQ filenames ([#582](https://github.com/nf-core/scrnaseq/issues/582)).
- Fix samplesheet metadata being empty (`nan`) in the combined h5ad files, because sample names did not match the samplesheet ([#636](https://github.com/nf-core/scrnaseq/pull/636)).
- Fix `--star_ignore_sjdbgtf`, which failed parameter validation as a boolean and crashed `STAR_STARSOLO` with a null path; it now runs STARsolo without `--sjdbGTFfile` ([#632](https://github.com/nf-core/scrnaseq/pull/632)).
- Fix `--aligner star --star_feature GeneFull` by updating the `star/starsolo` module (its version is now reported as `starsolo`) and passing the GeneFull matrices downstream ([#628](https://github.com/nf-core/scrnaseq/pull/628)).
- Require a supported `feature_type` on every input samplesheet row for `cellrangermulti` ([#461](https://github.com/nf-core/scrnaseq/issues/461)).
- Pass `--gex_barcode_sample_assignment` to `CELLRANGER_MULTI`, so Cell Ranger applies the provided barcode-sample assignment instead of ignoring it, and add a pipeline test for it ([#615](https://github.com/nf-core/scrnaseq/pull/615)).
- Add more input validation warnings so that the pipeline rejects conflicting `expected_cells` or `seq_center` values in grouped sample rows ([#603](https://github.com/nf-core/scrnaseq/issues/603)).
- Fix nf-test discovery of cellrangermulti pipeline tests by separating initialization workflow tests and consolidating the V(D)J pipeline test ([#600](https://github.com/nf-core/scrnaseq/issues/600))
- Fix `--cellranger_index` failing before `CELLRANGER_COUNT`, `CELLRANGERARC_COUNT` and `CELLRANGER_MULTI` start, by passing the index as the `[ meta, reference ]` tuple the modules expect ([#596](https://github.com/nf-core/scrnaseq/pull/596))
- Remove the hardcoded `time = { 120.h * task.attempt }` override for `FASTQC` in `conf/modules.config`. FASTQC now falls back to the `process_low` default (`4.h * task.attempt`), which is ample for the process and avoids submission failures on clusters whose QOS/partition wall-time caps are shorter than 120h.
- Increase runtime limits for cellbender and cellranger in `conf/modules.config` to avoid template updates resetting these limits ([#275](https://github.com/nf-core/scrnaseq/issues/275))
- Fix pipeline attempts to access igenomes buckets even with `--igenomes_ignore=true` [#568](https://github.com/nf-core/scrnaseq/issues/568)
- Fix `CELLRANGERARC_MKREF` failing with `Missing output file(s) ... expected` when building a reference from a user-supplied `--cellrangerarc_config`: the reference directory is now named after `--cellrangerarc_reference` (which must match the `genome` entry of the config) instead of expecting an extra `_reference` suffix. The default name for pipeline-generated configs (`cellrangerarc_reference`) is unchanged ([#574](https://github.com/nf-core/scrnaseq/issues/574))
- Fix `cellrangermulti` sending the CMO, OCM or probe barcode file to the wrong sample (or to none) when a sample name contains `_cmo`, `_ocm` or `_frna` ([#640](https://github.com/nf-core/scrnaseq/pull/640)).

## v4.2.0 - 2026-07-03

### Features

- Add `PREPARE_GENOME` subworkflow to bundle reference FASTA/GTF preparation (gunzip, gene filter, optional GTF source-column fix for Cell Ranger 10) ([#554](https://github.com/nf-core/scrnaseq/pull/554))
- Address [#512](https://github.com/nf-core/scrnaseq/issues/512), adding early validation of the cellranger multi barcode sheet ([#513](https://github.com/nf-core/scrnaseq/pull/513))
- Update `nf-core/cellranger` modules to Cell Ranger `10.0.0`, including output channel handling for multiplexed experiments ([#508](https://github.com/nf-core/scrnaseq/pull/508))
- Replace **alevinqc** with **qcatch** for simpleaf QC; add `--skip_qcatch` parameter ([#520](https://github.com/nf-core/scrnaseq/pull/520))
- Expose `--qcatch_n_partitions` for QCatch's empty-drops partition count, and run QCatch QC for all simpleaf protocols (chemistry omitted/inferred when a protocol has no QCatch mapping) ([#560](https://github.com/nf-core/scrnaseq/pull/560))
- Add legacy STAR iGenomes index compatibility (rnaseq-style `star_legacy` handling and `STAR_GENOMEPARAMS_UPGRADE` to rewrite STAR 2.6.x `genomeParameters.txt` metadata for modern STAR) ([#552](https://github.com/nf-core/scrnaseq/pull/552))

### Chore

- Clear all `nextflow lint` warnings (use `channel` factory API, explicit closure parameters, unused-parameter prefixes). ([#542](https://github.com/nf-core/scrnaseq/pull/542))
- Migrate local subworkflows to directory-based layout with `main.nf`, matching the new nf-core standard structure for modules and subworkflows ([#553](https://github.com/nf-core/scrnaseq/pull/553))
- Template update for nf-core/tools v3.5.1 ([#509](https://github.com/nf-core/scrnaseq/pull/509))
- Template update for nf-core/tools v4.0.2 ([#541](https://github.com/nf-core/scrnaseq/pull/541))
- Switch `ANNDATAR_CONVERT` to the official Bioconductor **anndataR** package on Bioconda and retire the custom `docker.io/nfcore/anndatar` image. ([#472](https://github.com/nf-core/scrnaseq/pull/472))
- Remove duplicate `process_gpu` config section ([#537](https://github.com/nf-core/scrnaseq/pull/537))

### Fixes

- Fix Cell Ranger `mkref` failure with NCBI iGenomes `GRCh38` GTF (`Curated Genomic` in the GTF source column) by replacing spaces in column 2 when using Cell Ranger aligners ([#554](https://github.com/nf-core/scrnaseq/pull/554))
- Fix [#375](https://github.com/nf-core/scrnaseq/issues/375): mismatch between index and probeset when cellranger multi is used without a prebuilt index and an FFPE probeset is passed ([#502](https://github.com/nf-core/scrnaseq/pull/502))
- Fix [#510](https://github.com/nf-core/scrnaseq/issues/510): Handle files with BOMs. ([#511](https://github.com/nf-core/scrnaseq/pull/511))
- Fix [#539](https://github.com/nf-core/scrnaseq/issues/539) and [#393](https://github.com/nf-core/scrnaseq/issues/393): genome and aligner index parameter handling by resolving iGenomes attributes in the entry workflow and passing reference paths explicitly into `SCRNASEQ`, restoring configurable pre-built indexes via custom `igenomes` configs (reverts [#483](https://github.com/nf-core/scrnaseq/pull/483) pipeline-wide params approach) ([#545](https://github.com/nf-core/scrnaseq/pull/545))
- Fix [#547](https://github.com/nf-core/scrnaseq/issues/547): allow iGenomes values to overwrite params explicitly set to `null` (e.g. on Seqera Platform) ([#548](https://github.com/nf-core/scrnaseq/pull/548))
- Fix strict syntax errors for Nextflow 26.04 compatibility ([#536](https://github.com/nf-core/scrnaseq/pull/536))
- Fix `modules.config` structure to make sure all ways of providing the `aligner` param work ([514](https://github.com/nf-core/scrnaseq/pull/514))
- Fix [515](https://github.com/nf-core/scrnaseq/issues/515), failure when running singleplex flex data by updating cellranger multi module ([517](https://github.com/nf-core/scrnaseq/pull/517))
- Fix [522](https://github.com/nf-core/scrnaseq/issues/522), protocol not being passed correctly when running cellranger multi ([524](https://github.com/nf-core/scrnaseq/pull/524))
- Fix [533](https://github.com/nf-core/scrnaseq/issues/533), FASTQC module results in naming collisions if files have same basename ([534](https://github.com/nf-core/scrnaseq/pull/534))

## v4.1.0 - 2025-08-01

### Features

- Fix simpleaf protocol name for 10xv4 ([#452](https://github.com/nf-core/scrnaseq/pull/452))
- Fix the workflow for cellranger-arc alignment and add new test with 10x multiome dataset ([#441](https://github.com/nf-core/scrnaseq/pull/441))
- Update `nf-core/cellranger` modules to tool version `9.0.1` ([#467](https://github.com/nf-core/scrnaseq/pull/467))
- Fix igenomes usage to correctly handle fasta and gtf files ([#469](https://github.com/nf-core/scrnaseq/pull/469))
- Update `cellranger/multi` module to latest version with nf-core tools ([#482](https://github.com/nf-core/scrnaseq/pull/482))
- Adapt pipeline to also parse `OCM` barcodes for `cellranger/multi` and update its documentation ([#482](https://github.com/nf-core/scrnaseq/pull/482))
- Fix that skip_multiqc parameter did not work ([#479](https://github.com/nf-core/scrnaseq/pull/479))
- Add the `accelerator` process directive to the `process_gpu` label ([#477](https://github.com/nf-core/scrnaseq/pull/477))
- Refactor iGenomes handling to expose params object pipeline-wide ([#483](https://github.com/nf-core/scrnaseq/pull/483))

### Documentation

- Update nextflow_schema.json ([#453](https://github.com/nf-core/scrnaseq/pull/453))
- Update `--cellranger_index` docs to point out that the base index directory is needed ([#458](https://github.com/nf-core/scrnaseq/pull/458))
- Update protocol documentation ([#459](https://github.com/nf-core/scrnaseq/pull/459))

### Chore

- Add ruff pre-commit check as linter/autoformatter for python scripts ([#464](https://github.com/nf-core/scrnaseq/pull/464))
- Template update for nf-core/tools v3.2.1 ([#466](https://github.com/nf-core/scrnaseq/pull/466))
- Template update for nf-core/tools v3.3.2 ([#474](https://github.com/nf-core/scrnaseq/pull/474))

## v4.0.0 - 2025-03-10

- Move `txp2gene` to `reference_genome_options` in schema as it is required by `kb_python` and `alevin` ([434](https://github.com/nf-core/scrnaseq/pull/434))
- Fix of additional path splitting for `txp2gene` ([433](https://github.com/nf-core/scrnaseq/pull/433))
- Add a checker so that `--fb_reference` does not break the pipeline in case `ab` files are not used in `cellranger multi` sub-workflow.
- Fix concatenation of multiple samples into the combined output AnnData ([416](https://github.com/nf-core/scrnaseq/pull/416))
- Make sure STARsolo velocity output is added to the combined output AnnData, if `star_feature = 'Gene Velocyto'` ([417](https://github.com/nf-core/scrnaseq/pull/417))
- Update cellbender module to latest nf-core version ([#419](https://github.com/nf-core/scrnaseq/pull/419/))
- Add profile for gpu processes ([#419](https://github.com/nf-core/scrnaseq/pull/419/))
- Update example usage command in README with valid reference genome parameter ([#339](https://github.com/nf-core/scrnaseq/issues/339))
- Removed `--kb_filter` parameter. Kallisto filtering is triggered by default and can be turned off with `ext.args` ([#421](https://github.com/nf-core/scrnaseq/issues/421))
- Document better that `cellbender` is used for empty drops calling and not the `emptydrops` method (([#420](https://github.com/nf-core/scrnaseq/issues/420)))
- Add `--limitBAMsortRAM` to STARsolo alignment, to make sure BAM sorting memory scales with the task memory ([#430](https://github.com/nf-core/scrnaseq/pull/430))
- Replace local modules for simpleaf, `SIMPLEAF_INDEX` and `SIMPLEAF_QUANT`, with their central modules from nf-core/modules, and update simpleaf subworkflows accordingly. ([424](https://github.com/nf-core/scrnaseq/pull/424))
- Fix of additional path splitting for `txp2gene` ([433](https://github.com/nf-core/scrnaseq/pull/433))
- Update documents related to `simpleaf`, `alevin`, `salmon`, and `alevin-fry` for consistency.([424](https://github.com/nf-core/scrnaseq/pull/424))
- Rename the default aligner from `alevin` to `simpleaf` for consistency.([424](https://github.com/nf-core/scrnaseq/pull/424))
- Update the `mtx_to_h5ad` template for `simpleaf` to start from the h5ad file generated by simpleaf.([424](https://github.com/nf-core/scrnaseq/pull/424))
- Upgrade alevinqc from 1.12.1 to 1.18.0 to match the latest output file structure of simpleaf.([424](https://github.com/nf-core/scrnaseq/pull/424))

## v3.0.0 - 2024-12-09

## Backwards-incompatible changes

- Remove universc workflow from pipeline ([#289](https://github.com/nf-core/scrnaseq/issues/289)).
- Remove emptydrops from the pipeline, in favor of cellbender ([#369](https://github.com/nf-core/scrnaseq/pull/369)).

## Additions

- Add `--save_align_intermeds` parameter that publishes BAM files to the output directory (for `starsolo`, `cellranger` and `cellranger multi`) ([#384](https://github.com/nf-core/scrnaseq/issues/384)).

## Fixes

- Add support for pre-built indexes in `genomes.config` file for `cellranger`, `cellranger-arc`, `simpleaf` and `simpleaf txp2gene` ([#371](https://github.com/nf-core/scrnaseq/issues/371)).
- Refactor matrix conversion code. Output from all aligners is initially converted to AnnData h5ad that is used for
  downstream code such as cellbender. H5ad objects are converted to Seurat and SingleCellExperiment at the end
  using anndataR. This reduced the pipeline complexity and resolved various issues relating to output format conversion
  ([#369](https://github.com/nf-core/scrnaseq/pull/369)).
- Fix problem with `test_full` that was not running out of the box, since code was trying to overwrite parameters in the workflow, which is not possible ([#366](https://github.com/nf-core/scrnaseq/issues/366)).

## v2.7.1 - 2024-08-13

- Fix that tests have not been executed with nf-test v0.9 ([#359](https://github.com/nf-core/scrnaseq/pull/359))
- Add support for 10XV4 chemistry ([#348](https://github.com/nf-core/scrnaseq/pull/348))
- Fix issues with predefined STAR index ([#350](https://github.com/nf-core/scrnaseq/pull/350))
- Update modules ([#351](https://github.com/nf-core/scrnaseq/pull/351))
- Fix resource specifications for `cellranger mkref`/`cellrangerarc mkref` ([#352](https://github.com/nf-core/scrnaseq/pull/352))

## v2.7.0 - 2024-06-03

- Apply `check_max` to AlevinQC time limit ([#335](https://github.com/nf-core/scrnaseq/pull/335))
- Update template to v2.14.1 ([#328](https://github.com/nf-core/scrnaseq/pull/328))
- Avoid filename collisions in cellranger-arc ([#321](https://github.com/nf-core/scrnaseq/pull/321))
- Add cellranger multi subworkflow ([#247](https://github.com/nf-core/scrnaseq/issues/247))
  - Add support for 10x multiplexed, multi-omics and FFPE samples
  - Allow the use of gzipped fasta and GTF files
- Fix that pipeline couldn't run without GTF file, even when an aligner index was specified ([#322](https://github.com/nf-core/scrnaseq/pull/322))

## v2.6.0 - 2024-04-16

- Update cellranger to v8.0.0 ([#317](https://github.com/nf-core/scrnaseq/pull/317))
- Change from pytests to nf-test ([#291](https://github.com/nf-core/scrnaseq/pull/291))
- Update template to v2.13.1 ([#309](https://github.com/nf-core/scrnaseq/pull/309))
- Update to kallisto|bustools v0.28.2 ([#294](https://github.com/nf-core/scrnaseq/pull/294))
- Fix cellrangerarc matrix conversions and protocol selection ([#300](https://github.com/nf-core/scrnaseq/pull/300))
- Add new emptydrops calling module ([#301](https://github.com/nf-core/scrnaseq/pull/301))
- Update cellranger modules to latest version ([[#316](https://github.com/nf-core/scrnaseq/issues/316)])

## v2.5.1 - 2024-01-23

- Template update to v2.12 ([#298](https://github.com/nf-core/scrnaseq/pull/298)).
- Fix that cellranger workflow couldn't be run and enable CI for this workflow ([#288](https://github.com/nf-core/scrnaseq/pull/288)).
- Update modules ([#288](https://github.com/nf-core/scrnaseq/pull/288)).

## v2.5.0 - 2024-01-02

- Update template to v2.11.1 ([#279](https://github.com/nf-core/scrnaseq/pull/279))
- Add support for paired GEX+ATAC sequencing using cellranger-arc ([#274](https://github.com/nf-core/scrnaseq/pull/274))
- Increase default runtime limits for some processes ([#281](https://github.com/nf-core/scrnaseq/pull/281), [#284](https://github.com/nf-core/scrnaseq/pull/284))
- Better support for custom protocols ([#273](https://github.com/nf-core/scrnaseq/pull/273)).
  - The universc protocol is now specified via the `--protocol` flag
  - Any protocol specified is now passed to the respective aligner
  - Added a section to the documentation

## v2.4.1 - 2023-09-28

- Fix whitelist logic for dropseq ([#267](https://github.com/nf-core/scrnaseq/pull/267))
- Fix false-positive filename check in cellranger module ([#261](https://github.com/nf-core/scrnaseq/pull/261))
- Template update to v2.10 ([#269](https://github.com/nf-core/scrnaseq/pull/269))

## v2.4.0 - 2023-08-16 Lime Platinum Crab

- Fix typo causing empty version imformation for mtx_conversion subworkflow ([#254](https://github.com/nf-core/scrnaseq/pull/254))
- Add `singularity.registry = 'quay.io'` and bump NF version to 23.04.0 ([#237](https://github.com/nf-core/scrnaseq/pull/237))
- Fixed issue with file collisions while using cellranger ([#232](https://github.com/nf-core/scrnaseq/pull/232))
- Fix issue where multiqc inputs tried to access objects that did not exist ([#239](https://github.com/nf-core/scrnaseq/pull/239))
- Removed `public_aws_ecr` profile ([#242](https://github.com/nf-core/scrnaseq/pull/242))
- Include cellranger in MultiQC report ([#244](https://github.com/nf-core/scrnaseq/pull/244))
- Nf-core template update to v2.9 ([#245](https://github.com/nf-core/scrnaseq/pull/245))
- Update cellranger and fastqc module ([#246](https://github.com/nf-core/scrnaseq/pull/246)).
  The [updated cellranger module](https://github.com/nf-core/modules/pull/3537) now automatically renames input FASTQ
  files to match the expected naming conventions.

## v2.3.2 - 2023-06-07 Sepia Samarium Salmon

- Move containers for pipeline to quay.io ([#233](https://github.com/nf-core/scrnaseq/pull/233))

## v2.3.1 - 2023-06-02 Yellow Strontium Pinscher

- Add `public_aws_ecr` config for using the AWS mirror of containers where possible ([#225](https://github.com/nf-core/scrnaseq/pull/225))

## v2.3.0 Steelblue Waspaloy Dachshund

- Fix problem on samplesheet check related to amount of columns ([[#211](https://github.com/nf-core/scrnaseq/issues/211)])
- Fixed bug in starsolo output cardinality.

## v2.2.0

- Added support to output 10x count files in text format.
- Add gene symbols to count matrices
- Added UniverSC aligner to implement open-source version of Cell Ranger with wrapper for 40 technologies
- Update cellranger to v7.1.0 ([#205](https://github.com/nf-core/scrnaseq/pull/205)).

### Fixes

- Autocanceling previous CI runs when new changes are pushed.
- Fixed [#193](https://github.com/nf-core/scrnaseq/issues/177) by updating the Seurat container directive
- Fixed [#177](https://github.com/nf-core/scrnaseq/issues/177) by adjusting the channels generation and usage when skipping fastqc
- Fixed [#173](https://github.com/nf-core/scrnaseq/issues/173) by adjusting parameter type and adding them to modules.config
- Fixed [#170](https://github.com/nf-core/scrnaseq/issues/170) by adding UniverSC subworkflow using new module
- Fixed [#196](https://github.com/nf-core/scrnaseq/issues/196) by adjusting runtime requirements for AlevinQC
- Fixed [#191](https://github.com/nf-core/scrnaseq/issues/191) by updating simpleAF containers to latest version

## v2.1.0 - 2022-10-06 "Green Mercury Siberian Husky"

- Alevin workflow updated to use Alevin-Fry via simpleaf - thanks to @rob-p for supporting this and @fmalmeida implementing the support

### Fixes

- Fixed Kallistobustools workflow [#123](https://github.com/nf-core/scrnaseq/issues/123) by upgrading to nf-core/modules module
- Fixed matrix conversion error when running STAR with --soloFeatures GeneFull [#135](https://github.com/nf-core/scrnaseq/pull/135)
- Fixed seurat matrix conversion error when running with conda profile [#136](https://github.com/nf-core/scrnaseq/pull/136)
- Fixed Kallistobustools module [#116](https://github.com/nf-core/scrnaseq/issues/116). By updating nf-core module and making sure conversion modules take into account the different outputs produced by kallisto standard and non-standard workflows.
- Updated pipeline template to [nf-core/tools 2.6](https://github.com/nf-core/tools/releases/tag/2.6)

## v2.0.0 - 2022-06-17 "Gray Nickel Beagle"

- Pipeline ported to dsl2
- Template update with latest nf-core/tools v2.1
- Added cellranger v.7.0.0 subworkflow
- Added full size tests

### Fixes

- Make sure pipeline runs on multiple samples [#77](https://github.com/nf-core/scrnaseq/pull/77)
- Fix issue where STARsolo always uses 10XV2 chemistry [#60](https://github.com/nf-core/scrnaseq/issues/60)

## v1.1.0 - 2021-03-24 "Olive Mercury Corgi"

- Template update with latest nf-core/tools v1.13.2
- Parameters JSON Schema added [#42](https://github.com/nf-core/scrnaseq/issues/42)
- [25](https://github.com/nf-core/scrnaseq/issues/25) Fix small documentation error with wrong parameter for txp2gene

### Fixes

- [#20](https://github.com/nf-core/scrnaseq/issues/20) Fix Transcriptome Fasta argument not detected well
- [#21](https://github.com/nf-core/scrnaseq/issues/21) Fix `--kallisto_index` being ignored

## v1.0.0 - 2019-11-28 "Tiny Aluminium Crab"

Initial release of nf-core/scrnaseq, created with the [nf-core](http://nf-co.re/) template.
This includes the following workflow options:

- Salmon Alevin + AlevinQC
- STARSolo
- Kallisto / BUStools
