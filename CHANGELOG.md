# Changelog

All notable changes to COSAP-NX will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Bowtie2 mapper (`library="bowtie2"`, `"bowtie"` also works), COSAP's bowtie2 + samtools sort. Needs the index next to the fasta (`bowtie2-build <ref> <ref>`)
- Somatic calling with GATK Mutect2 (`VariantCaller(library="mutect2")`, `"mutect"` also works): tumor + normal or tumor-only, then FilterMutectCalls and the SNP/indel/other split, like COSAP
- `VariantCaller(bed_file=)`, used by Mutect2, VarScan somatic, VarDict and Manta
- Germline calling with VarScan (`VariantCaller(library="varscan_germline")`): COSAP's samtools mpileup | varscan mpileup2snp, so SNPs only. Adds `--output-vcf 1`, which COSAP leaves out (it saves VarScan's table format as `.vcf`)
- Slow test: a real 3x3 (BWA/BWA2/Bowtie2 x DeepVariant/HaplotypeCaller/VarScan) on the 10p1mb chr20 FASTQ, scored against the truth set, plus BAM -> VarScan
- Somatic calling with VarScan (`VariantCaller(library="varscan")`, `"varscan2"` also works): COSAP's samtools mpileup of normal + tumor | varscan somatic, then processSomatic. Needs a normal. The step's VCF is the SNP + indel calls processSomatic marks Somatic; COSAP's is the raw SNP output, which also holds every germline and LOH site
- Somatic calling with SomaticSniper (`VariantCaller(library="somaticsniper")`): COSAP's `bam-somaticsniper -G -L`. Needs a normal, no bed file option (same as COSAP)
- Somatic calling with Strelka2 (`VariantCaller(library="strelka")`): COSAP's configure + runWorkflow. Needs a normal, no bed file option. The step's VCF is the SNVs + indels; COSAP's is the SNVs only
- Somatic calling with VarDict (`VariantCaller(library="vardict")`, `"vardictjava"` also works): COSAP's vardict-java | testsomatic.R | var2vcf_paired.pl. Needs a normal and a bed file. The step's VCF is the records VarDict marks StrongSomatic or LikelySomatic; COSAP's is var2vcf's whole output, which also holds every germline and LOH site
- Somatic calling with MuSE (`VariantCaller(library="muse")`): COSAP's MuSE call + MuSE sump -E with dbSNP. Needs a normal and the new `Pipeline(dbsnp=)` (`set_dbsnp()`, `references.dbsnp`, like COSAP's `LibraryPaths.DBSNP`), no bed file option. SNVs only
- Somatic calling with Octopus (`VariantCaller(library="octopus")`): COSAP's `octopus --normal-sample`. Needs a normal, no bed file option. The step's VCF is the records Octopus flags SOMATIC; COSAP's is Octopus's whole output, which also holds the germline calls
- BAM quality control (`QualityController(library, input_step, bed_file=None)`, new `quality_control` stage) with mosdepth (`-n --fast-mode`, `--by` with a bed) or qualimap bamqc (HTML report, `--feature-file` with a bed), COSAP's commands. Default name is the input's, as in COSAP. Reports go to `results/bamqc/<tool>/`; nothing reads them, and a step that tries to stops the workflow before anything runs
- Microsatellite instability with MSIsensor-pro (`MSICaller(library="msisensor", normal, tumor)`, the `msi` stage, which was placeholder-only): COSAP's `msisensor-pro msi`. Needs a normal and the new `Pipeline(msisensor_microsatellites=)` (`set_msisensor_microsatellites()`, `references.msisensor_microsatellites`, like COSAP's `LibraryPaths.MSISENSOR_MICROSATELLITES`). Default name `<normal>_<tumor>_msisensor`, as in COSAP. Reports go to `results/msi/msisensor/msi_<name>.txt` (plus `_all`, `_dis`, `_unstable`); nothing reads them, like QC
- Structural variants with Manta (`VariantCaller(library="manta")`): COSAP's configManta.py + runWorkflow.py, `--callRegions --exome` with a bed file. Needs a tumor. Tumor-only keeps tumorSV like COSAP; with a normal it runs paired and keeps somaticSV (COSAP always ignores the normal). The bed is bgzipped and indexed first, which Manta needs and COSAP skips
- Copy number with CNVkit (`CNVCaller(library="cnvkit", normal, tumor, bed_file=None)`, new `cnv` stage): COSAP's `cnvkit.py batch` + `cnvkit.py genemetrics`. Needs a normal and the new `Pipeline(cnvkit_annotation=, cnvkit_access=)` (`set_cnvkit_annotation()`, `set_cnvkit_access()`, `references.cnvkit_annotation`/`cnvkit_access`, like COSAP's `LibraryPaths.CNVKIT_ANNOTATION` and `CNVKIT_ACCESS`). The bed is the targets; without one it runs `--method wgs` (COSAP passes a bare `--targets`, which cnvkit refuses). Default name `<normal>_<tumor>_cnvkit`, as in COSAP. Gene metrics go to `results/cnv/cnvkit/cnv_<name>.txt`, batch's files to `results/cnv/cnvkit/<name>/`; nothing reads them, like QC and MSI
- Gene fusions with GeneFuse (`GeneFusionCaller(library="genefuse", input_step)`, the `genefusion` stage, which was placeholder-only): COSAP's `genefuse -r -f -1 -2 -j -h -t` on the raw FASTQ pair (a Trimmer or BAM is refused, like COSAP's builder). Needs the new `Pipeline(genefuse_cancer_gene_list=)` (`set_genefuse_cancer_gene_list()`, `references.genefuse_cancer_gene_list`, like COSAP's `LibraryPaths.GENEFUSE_CANCER_GENE_LIST`, GeneFuse's `genes/cancer.hg38.csv`). Default name is the reads' name, as in COSAP. Reports go to `results/gene_fusion/genefuse/gene_fusion_<name>.json` and `.html`; nothing reads them. Slow test on simulated reads with a CLTC-RARA fusion (`tests/data/simulate_fusion.py`)
- Variant annotation with Ensembl VEP (`Annotator("vep", input_step)`, new `annotation` stage): COSAP's `vep --cache --offline --tab -e --fork --show_ref_allele` on a caller's VCF (anything else or a gVCF is refused). Needs the new `Pipeline(vep_cache=)` (`set_vep_cache()`, `references.vep_cache`, like COSAP's `LibraryPaths.ENSEMBL_VEP`), a VEP cache directory; container `ensemblorg/ensembl-vep:release_116.3` with the 116 GRCh38 cache. Default name `<input>_vep`, as in COSAP. Tables go to `results/annotation/vep/annotated_<name>.tsv` (plus VEP's `_summary.html`); nothing reads them. Slow test on the SEQC2 pair's Mutect2 calls (BAMs -> Mutect2 -> VEP in one run)
- Slow test for Manta on the SEQC2 pair, checked against the SEQC2 high-confidence somatic SV set (Talsania et al. 2022) in the window
- Slow test on a real tumor/normal pair (SEQC2 HCC1395, chr17 slice) scored against the SEQC2 truth set, for Mutect2, VarScan, SomaticSniper, Strelka, VarDict, MuSE and Octopus (in its own file, `pytest -m long`, about 35 min), plus an MSIsensor-pro sanity check (low score on the microsatellite-stable pair)

### Changed
- `bed_file` on a caller that can't use it (DeepVariant, HaplotypeCaller, VarScan germline, SomaticSniper) stops the workflow before anything runs. COSAP and earlier versions ignored it silently and called everywhere

## [0.4.0] - 2026-11-29

### Added
- Trimming with fastp (`Trimmer`)
- Duplicate marking with Picard MarkDuplicates or GATK MarkDuplicatesSpark (`MDUP(spark=)`), `duplicate_handling_method` like COSAP
- BQSR with GATK BaseRecalibrator + ApplyBQSR (`Recalibrator(bed_file=)`)
- `Pipeline(known_sites=)` / `set_known_sites()` for the BQSR known sites
- Slow test runs COSAP's default chain (BWA -> MDUP -> BQSR -> HaplotypeCaller) next to plain BWA -> HaplotypeCaller

## [0.3.0] - 2026-11-22

### Added
- COSAP-style steps that point at their inputs: `Trimmer`, `Mapper`, `MDUP(spark=)`, `Recalibrator`, `VariantCaller(germline=, tumor=)`
- Many steps per stage in one run, e.g. 2 mappers x 2 callers; the steps a step reads from are added automatically
- BWA-MEM2 mapper (`library="bwa2"`)
- `results/variants.json` listing every VCF with its mapper, caller and sample
- `VariantComparator.from_results()`, and `run_pipeline(compare=True, truth_vcf=)` / `cosap-nx-run --compare` to compare each sample after a run
- Placeholder steps for tools that aren't ported yet, runnable with `-stub-run`
- Per-step cpus/memory, shown in the trace
- pytest suite in three layers: fast (API, comparator), `-m stub` (workflow wiring), `-m slow` (real chr20 run)

### Changed
- `params.json` lists steps per stage and links them as `"stage/name"` instead of the old flat format
- `VariantCaller(normal_sample=)` is now `germline=`, like COSAP
- FASTQ input goes through a `Mapper` instead of straight into `VariantCaller`
- `nf/main.nf` split into modules under `nf/modules/`
- `build()` defaults to 4 CPUs / 8 GB

### Removed
- `nf/conf/base.config`

## [0.2.0] - 2026-01-10

### Added
- **VariantComparator class** - Complete comparison infrastructure matching COSAP API
- **HaplotypeCaller support** - GATK HaplotypeCaller germline variant calling
- **Visual comparison methods**:
  - `draw_venn_diagram()` - Auto-detecting 2-way or 3-way Venn diagrams
  - `draw_venn2_plot()` - 2-way Venn diagram
  - `draw_venn3_plot()` - 3-way Venn diagram
  - `draw_upset_plot()` - UpSet plot for set intersections
  - `draw_similarity_plot()` - Jaccard similarity heatmap
  - `draw_precision_recall_plot()` - Precision/recall scatter plot
- **Metrics computation methods**:
  - `compute_statistics()` - Variant counts (SNPs, indels, totals) per pipeline
  - `compute_overlap()` - Pairwise overlap analysis with Jaccard similarity
  - `compute_metrics_vs_truth()` - Precision, recall, F1 scores vs ground truth
- **Utility methods**:
  - `get_variants()` - Access raw variant DataFrame for custom analysis
  - `create_intersection_bed()` - Export variant sets with set operations (`&`, `|`, `~`)
- **Automatic chromosome name normalization** - Handles chr20 vs 20 naming differences
- Comparison example script (`compare_deepvariant_haplotypecaller.py`)
- Advanced comparison test script (`test_advanced_comparison.py`)

### Changed
- Version bumped to 0.2.0
- Updated dependencies: matplotlib, seaborn, matplotlib-venn, upsetplot, scikit-learn

### Technical Details
- VariantComparator API matches COSAP's VariantComparator exactly
- Uses bcftools for efficient VCF operations (stats, isec)
- Lazy loading of variant data (only when visualization methods called)
- All plots saved as PNG files (non-interactive backend)
- Pipeline naming convention: `{mapper}_{caller}` (e.g., "bwa_deepvariant")

### Validated
- Tested comparison between DeepVariant and HaplotypeCaller on chr20 test data
- Verified all visualization methods generate correct plots
- Confirmed metrics match expected values (precision, recall, F1)
- Validated BED file export with set operations
- Chromosome normalization tested with chr20 vs 20 naming

## [0.1.2] - 2026-01-04

### Added
- **Mapper class** for alignment-only workflows (COSAP-compatible API)
- **Alignment-only mode**: FASTQ → BAM without variant calling
- **Modular preprocessing architecture**: VariantCaller accepts Mapper input for component chaining
- FASTQ alignment support using BWA-MEM
- FastqReader class for paired-end FASTQ input configuration
- BWA_ALIGN Nextflow process with automatic sorting and indexing
- Read group handling (@RG tags: ID, SM, PL, LB, PU)
- Support for .64 BWA index files (large genomes like hg38)
- Custom read group configuration via Mapper params
- Mulled container with BWA 0.7.17 + samtools 1.15.1
- germline_from_fastq.py example script
- **alignment_only.py example**: Demonstrates FASTQ → BAM workflow
- **mapper_chaining.py example**: Demonstrates Mapper → VariantCaller composition
- COSAP capabilities analysis document
- Graduation project roadmap document

### Changed
- VariantCaller now accepts Union[BamReader, List[FastqReader], Mapper]
- Pipeline.add() now accepts Union[Mapper, VariantCaller]
- Nextflow workflow supports 3 modes: alignment-only, full pipeline, BAM-only
- Updated API documentation with Mapper and modular workflow examples
- Updated user guide with FASTQ workflow examples
- Resource configuration: BWA process uses 8 CPUs, 12 GB memory

### Technical Details
- Complete FASTQ → BAM → VCF workflow
- Alignment-only workflow: FASTQ → BAM (stop before variant calling)
- Component chaining: Mapper output feeds into VariantCaller
- BWA-MEM alignment with piped samtools sort
- Backward compatible with v0.1.0 (BAM input still works)
- Branching workflow: FASTQ mode vs BAM mode vs alignment-only mode
- Read groups fully configurable (SM required, ID/PL/LB/PU optional)

### Validated
- Tested with NA12878 chr20 FASTQ data
- Tested with homework exome data (4.7M read pairs)
- Alignment quality: 98.6% mapping rate, 96.8% properly paired
- Successful alignment and variant calling
- Proper BAM indexing and read group assignment
- Mapper class integration with VariantCaller verified

## [0.1.0] - 2025-12-22

### Added
- Nextflow DSL2 germline variant calling pipeline
- DeepVariant integration (v1.6.0)
- Python API wrapper mimicking COSAP's builder pattern
- BamReader class for BAM input configuration
- VariantCaller class for variant calling configuration
- Pipeline class for workflow orchestration
- PipelineRunner for Nextflow execution
- Comprehensive documentation (SETUP, USER_GUIDE, API_REFERENCE)
- Example germline calling script
- GIAB benchmarking validation (100% SNP recall/precision)

### Technical Details
- Nextflow 25.10.2+ compatibility
- Docker integration for reproducibility
- Configurable CPU/memory resources
- Support for WGS model
- GVCF output option

### Validated Against
- GIAB NA12878 v3.3.2 truth set
- chr20:10MB-10.1MB test region
- hap.py benchmarking tool

### Known Limitations
- Single-sample germline calling only
- DeepVariant only
- No BAM preprocessing (alignment, marking duplicates)
- No joint calling support
- No BED file region filtering
