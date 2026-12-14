# COSAP-NX API Reference

Everything is imported from `cosap_nx`:

```python
from cosap_nx import (
    FastqReader, BamReader,
    Trimmer, Mapper, MDUP, Recalibrator, QualityController, VariantCaller, MSICaller, CNVCaller, GeneFusionCaller, Annotator,
    Pipeline, PipelineRunner, VariantComparator,
)
```

Steps point at the step(s) they read from, like in COSAP. Nothing runs until `PipelineRunner.run_pipeline()`.

---

## Inputs

### FastqReader

```python
FastqReader(filename: str, read: int, name: str = None, platform: str = "ILLUMINA")
```

One FASTQ file. Paired-end input is a list of two readers with `read=1` and `read=2`.

| Argument | Description |
|----------|-------------|
| `filename` | Path to the FASTQ file. Must exist. |
| `read` | 1 or 2. |
| `name` | Sample name. If not given, taken from the filename: `sample_R1.fastq.gz` → `sample`. Give both reads the same name. |

### BamReader

```python
BamReader(filename: str, name: str = None)
```

An aligned BAM. `name` defaults to the filename without `.bam`. `build()` checks that the BAM and its index (`<bam>.bai` or `<name>.bai`) exist.

---

## Steps

Every step has a `name`. If you don't give one, it is built from the input's name like in COSAP. Names only have to be unique within a stage, but two different steps with the same name in one stage is an error.

### Trimmer

```python
Trimmer(input_step: List[FastqReader], name: str = None)
```

Read trimming with fastp, as in COSAP (no options). Default name: the sample name.

### Mapper

```python
Mapper(library: str, input_step: Union[List[FastqReader], Trimmer], params: dict = {}, name: str = None)
```

| Argument | Description |
|----------|-------------|
| `library` | `"bwa"`, `"bwa2"` or `"bowtie2"` (`"bowtie"` also works). |
| `input_step` | A FASTQ pair or a `Trimmer`. |
| `params` | Must contain `read_groups` with at least `SM`, like in COSAP. Other read group fields (`ID`, `LB`, `PL`, `PU`) are optional. |

Default name: `<input>_<library>`, e.g. `sample_bwa`.

### MDUP

```python
MDUP(input_step: Union[Mapper, BamReader], name: str = None, spark: bool = True, duplicate_handling_method: str = "delete")
```

Duplicate marking. `spark=True` is GATK MarkDuplicatesSpark, `False` is Picard MarkDuplicates, as in COSAP. `duplicate_handling_method="delete"` removes duplicates (COSAP's default), anything else only flags them. Keeps its input's name. The input BAM must be coordinate-sorted.

### Recalibrator

```python
Recalibrator(input_step: Union[MDUP, Mapper, BamReader], name: str = None, bed_file: str = None)
```

Base quality score recalibration (GATK BaseRecalibrator + ApplyBQSR). Uses the pipeline's `known_sites`. With `bed_file`, both run only on those regions and the output BAM only has the reads inside them. Keeps its input's name.

### QualityController

```python
QualityController(library: str, input_step: Union[Mapper, MDUP, Recalibrator, BamReader], bed_file: str = None, name: str = None)
```

BAM quality control, COSAP's commands. `"mosdepth"` runs `mosdepth -n --fast-mode` and writes `results/bamqc/mosdepth/<name>.mosdepth.summary.txt` and the coverage distribution; with `bed_file` it also reports coverage per region (`--by`, `<name>.regions.bed.gz`). `"qualimap"` runs `qualimap bamqc` and writes its HTML report and `genome_results.txt` to `results/bamqc/qualimap/<name>/`; with `bed_file` it also reports the reads inside the regions (`--feature-file`). Qualimap's Java gets 3/4 of the step's memory.

Keeps its input's name, as in COSAP, so a second QC step on the same input needs its own `name`. Nothing reads its output.

### VariantCaller

```python
VariantCaller(
    library: str,
    germline: Union[Mapper, MDUP, Recalibrator, BamReader] = None,
    tumor: Union[Mapper, MDUP, Recalibrator, BamReader] = None,
    params: dict = {},
    name: str = None,
    gvcf: bool = False,
    bed_file: str = None,
)
```

| Argument | Description |
|----------|-------------|
| `library` | `"deepvariant"`, `"haplotypecaller"`, `"varscan_germline"`, `"mutect2"` (`"mutect"` also works, as in COSAP) `"varscan"` (`"varscan2"` also works), `"somaticsniper"`, `"strelka"`, `"vardict"` (`"vardictjava"` also works), `"muse"`, `"octopus"` or `"manta"` (structural variants). Others (e.g. `"varnet"`) only run with `-stub-run`. |
| `germline` | The normal sample. Germline callers only use this one. |
| `tumor` | The tumor sample, for somatic callers. |
| `params` | DeepVariant: `model_type` (`WGS`, `WES` or `PACBIO`, default `WGS`). Mutect2: `germline_sample_name`, the SM of the normal (read from the normal BAM if not given). VarDict: `germline_sample_name` and `tumor_sample_name` (read from the BAMs if not given). Octopus: `germline_sample_name`, as for Mutect2. |
| `gvcf` | DeepVariant writes a gVCF next to the VCF. HaplotypeCaller writes only the gVCF, as in COSAP. |
| `bed_file` | Mutect2, VarScan somatic, VarDict and Manta only call in these regions (VarDict needs one). The other callers would ignore it (as in COSAP), so the workflow stops with an error instead. |

VarScan (`varscan_germline`) runs COSAP's `samtools mpileup | varscan mpileup2snp`, so it calls SNPs only, never indels. Its output is a real VCF (COSAP's command leaves out `--output-vcf`); the sample column is VarScan's default `Sample1`.

Mutect2 runs tumor-only when there's no `germline`. Its VCF in `results/vcf/mutect2/<name>.vcf.gz` is FilterMutectCalls' output (every call, with PASS or the filter that failed); next to it are the unfiltered calls and the PASS calls split into `snp_`, `indel_` and `other_variants_<name>.vcf.gz`, as in COSAP.

VarScan somatic (`varscan`) needs both `germline` and `tumor`. It runs COSAP's `samtools mpileup | varscan somatic`, then `varscan processSomatic` on the SNP and the indel output. Its VCF in `results/vcf/varscan/<name>.vcf.gz` holds the SNPs and indels processSomatic marks Somatic. COSAP uses varscan somatic's raw SNP output as the step's VCF instead, but that file has every germline and LOH site too, all with FILTER PASS. The raw files (`snp_`, `indel_<name>.vcf.gz`) and every processSomatic split (`.Somatic`, `.Germline`, `.LOH`, each with a high-confidence `.hc` subset) are next to it.

SomaticSniper (`somaticsniper`) needs both `germline` and `tumor`. It runs COSAP's `bam-somaticsniper -G -L` (no gain-of-reference or LOH sites). It has no bed file option, like COSAP. The FILTER column is empty; the somatic score is in the `SSC` format field.

Strelka (`strelka`) needs both `germline` and `tumor`. It runs COSAP's `configureStrelkaSomaticWorkflow.py` and `runWorkflow.py`, with no bed file option and no Manta, like COSAP. Its VCF in `results/vcf/strelka/<name>.vcf.gz` holds the somatic SNVs and indels together (COSAP's step VCF is the SNVs only); Strelka's own files are next to it as `snp_` and `indel_<name>.vcf.gz`. Most records are filtered (`LowEVS`), so use the PASS calls for counts.

VarDict (`vardict`) needs `germline`, `tumor` and `bed_file`. It runs COSAP's `vardict-java | testsomatic.R | var2vcf_paired.pl` in the bed's regions. Its VCF in `results/vcf/vardict/<name>.vcf.gz` holds the records VarDict marks `StrongSomatic` or `LikelySomatic` (INFO `STATUS`), with their FILTER, so use the PASS calls for counts. COSAP's step VCF is var2vcf's whole output, which also has every germline and LOH site, mostly PASS; it is next to it as `all_<name>.vcf.gz`.

MuSE (`muse`) needs `germline`, `tumor` and the pipeline's `dbsnp`. It runs COSAP's `MuSE call` and `MuSE sump -E` (exome mode, like COSAP) with dbSNP, no bed file option. SNVs only. Its VCF in `results/vcf/muse/<name>.vcf.gz` has the PASS calls and MuSE's lower tiers (`Tier1`–`Tier5` in FILTER), so use the PASS calls for counts.

Octopus (`octopus`) needs both `germline` and `tumor`. It runs COSAP's `octopus -I normal tumor --normal-sample <name>`, no bed file option. Its VCF in `results/vcf/octopus/<name>.vcf.gz` holds the records Octopus flags `SOMATIC` (INFO), with their FILTER, so use the PASS calls for counts. COSAP's step VCF is Octopus's whole output, which also has the germline calls, about 2,000 of them PASS on the test pair; it is next to it as `all_<name>.vcf.gz`. Octopus is slow: on the 2 Mb SEQC2 test slice it takes about 35 min and uses one core whatever `cpus` is.

Manta (`manta`) calls structural variants and needs a `tumor`. It runs COSAP's `configManta.py` and `runWorkflow.py -m local`. COSAP always runs it tumor-only and keeps `tumorSV`; here a `germline`, when given, goes in as `--normalBam` and the step's VCF is `somaticSV` instead. Tumor-only works as in COSAP. With `bed_file` it calls only in those regions in exome mode (`--callRegions --exome`, as in COSAP); the bed is sorted, bgzipped and indexed first, which Manta requires and COSAP leaves out. The VCF is in `results/vcf/manta/<name>.vcf.gz`; Manta's other files are next to it as `candidateSV_`, `candidateSmallIndels_` and (with a normal) `diploidSV_<name>.vcf.gz`. Records are breakends and SV alleles (`<DEL>`, `<DUP:TANDEM>`, `<INS>`, `BND`), so the comparator's SNP/indel counts don't mean much for it.

At least one of `germline` and `tumor` is required. Default name: the input names and the library joined, e.g. `sample_bwa_deepvariant` or `normal_bwa_tumor_bwa_mutect`.

---

### MSICaller

```python
MSICaller(library: str, normal: Union[Mapper, MDUP, Recalibrator, BamReader], tumor: Union[Mapper, MDUP, Recalibrator, BamReader], name: str = None)
```

Microsatellite instability. `"msisensor"` (COSAP's name) runs COSAP's `msisensor-pro msi -d <list> -n normal -t tumor` with the pipeline's `msisensor_microsatellites`. Both `normal` and `tumor` are required. It writes `results/msi/msisensor/msi_<name>.txt`, the summary (sites with enough coverage, unstable sites, and their percentage, the MSI score), and msisensor-pro's `_all` (every site), `_dis` (read length distributions) and `_unstable` files next to it.

Default name: `<normal>_<tumor>_<library>`, as in COSAP. Nothing reads its output.

### CNVCaller

```python
CNVCaller(library: str, normal: Union[Mapper, MDUP, Recalibrator, BamReader], tumor: Union[Mapper, MDUP, Recalibrator, BamReader], name: str = None, bed_file: str = None)
```

Copy number variation. `"cnvkit"` (COSAP's name) runs COSAP's `cnvkit.py batch tumor --normal normal --targets <bed> --annotate <annotation> --fasta <ref> --access <access>`, then `cnvkit.py genemetrics` on the tumor's `.cnr`, with the pipeline's `cnvkit_annotation` and `cnvkit_access`. Both `normal` and `tumor` are required. Without `bed_file` it runs `--method wgs` instead of `--targets` (COSAP's command has a bare `--targets` there, which CNVkit refuses). It writes `results/cnv/cnvkit/cnv_<name>.txt`, the gene metrics table (genes with a copy number change: log2 ratio, depth, weight, number of bins), and batch's files in `results/cnv/cnvkit/<name>/` (`.cnr`, `.cns`, `.call.cns`, `.bintest.cns`, target/antitarget coverages, `reference.cnn`, the target/antitarget beds).

Default name: `<normal>_<tumor>_<library>`, as in COSAP. Nothing reads its output.

### GeneFusionCaller

```python
GeneFusionCaller(library: str, input_step: List[FastqReader], name: str = None)
```

Gene fusions. `"genefuse"` (COSAP's name) runs COSAP's `genefuse -r <ref> -f <gene list> -1 <R1> -2 <R2> -j <json> -h <html> -t <cpus>` with the pipeline's `genefuse_cancer_gene_list`. The input is a FASTQ pair (two `FastqReader`s), as in COSAP, which runs it on the raw reads; a `Trimmer` or a BAM is a `TypeError`. It writes `results/gene_fusion/genefuse/gene_fusion_<name>.json` (each fusion with its genes, exon/intron and breakpoint positions, supporting reads) and `gene_fusion_<name>.html`.

Default name: the reads' name, as in COSAP. Nothing reads its output.

### Annotator

```python
Annotator(library: str, input_step: VariantCaller, sample_name: str = None, name: str = None)
```

Variant annotation. The argument order is COSAP's (`input_step` first). `"vep"` (COSAP's name) runs COSAP's `vep -v --fa <ref> -i <vcf> -o <tsv> --dir <cache> --dir_cache <cache> --fasta <ref> --cache --offline --tab -e --fork <cpus> --force_overwrite --show_ref_allele` with the pipeline's `vep_cache`. The input is a `VariantCaller` (its main VCF; anything else is a `TypeError`, a caller with `gvcf=True` a `ValueError`). It writes `results/annotation/vep/annotated_<name>.tsv`: VEP's tab-separated table, one row per variant and overlapping feature (transcript, regulatory region), with the consequence, gene symbol, HGVS, protein change, SIFT/PolyPhen, known variant IDs and population frequencies (`-e` is `--everything`). `sample_name` is accepted like COSAP's, VEP doesn't use it.

Default name: `<input>_<library>`, as in COSAP. Nothing reads its output.

---

## Pipeline

```python
Pipeline(ref_fasta: str = None, known_sites: List[str] = [], dbsnp: str = None, msisensor_microsatellites: str = None,
         cnvkit_annotation: str = None, cnvkit_access: str = None, genefuse_cancer_gene_list: str = None,
         vep_cache: str = None)
```

`known_sites` are the VCFs BQSR uses (e.g. dbSNP, Mills, 1000G), each with a `.tbi` or `.idx`. Only needed with a `Recalibrator`.

`dbsnp` is a bgzipped dbSNP VCF with a `.tbi` (COSAP's `LibraryPaths.DBSNP`). Only needed with MuSE.

`msisensor_microsatellites` is the microsatellite list of the reference, from `msisensor-pro scan -d <ref> -o <list>` (COSAP's `LibraryPaths.MSISENSOR_MICROSATELLITES`). Only needed with an `MSICaller`.

`cnvkit_annotation` is a refFlat gene annotation (e.g. UCSC's `refFlat.txt`, COSAP's `LibraryPaths.CNVKIT_ANNOTATION`) and `cnvkit_access` the reference's accessible regions, from `cnvkit.py access <ref> -s 5000 -o <bed>` (COSAP's `LibraryPaths.CNVKIT_ACCESS`). Only needed with a `CNVCaller`.

`genefuse_cancer_gene_list` is the GeneFuse gene list, a CSV of the genes to look for fusions in with their exon coordinates (e.g. GeneFuse's `genes/cancer.hg38.csv`, COSAP's `LibraryPaths.GENEFUSE_CANCER_GENE_LIST`). Only needed with a `GeneFusionCaller`.

`vep_cache` is a VEP cache directory, the folder holding `homo_sapiens/<version>_<assembly>/` (COSAP's `LibraryPaths.ENSEMBL_VEP`, whose `cache/` subfolder this is). The cache version should match the container's VEP (release 116). Only needed with an `Annotator`.

### `add(step) -> Pipeline`

Adds a step. Steps it reads from are included automatically, so adding only the callers is enough. Returns the pipeline, so calls can be chained.

### `set_reference(ref_fasta) -> Pipeline`

Sets the reference fasta.

### `set_known_sites(known_sites) -> Pipeline`

Sets the known sites VCFs for BQSR.

### `set_dbsnp(dbsnp) -> Pipeline`

Sets the dbSNP VCF for MuSE.

### `set_msisensor_microsatellites(microsatellites) -> Pipeline`

Sets the microsatellite list for MSIsensor-pro.

### `set_cnvkit_annotation(cnvkit_annotation) -> Pipeline`, `set_cnvkit_access(cnvkit_access) -> Pipeline`

Set the refFlat annotation and the access file for CNVkit.

### `set_genefuse_cancer_gene_list(genefuse_cancer_gene_list) -> Pipeline`

Sets the gene list for GeneFuse.

### `set_vep_cache(vep_cache) -> Pipeline`

Sets the cache directory for VEP.

### `build(workdir: str, cpus: int = 4, memory: str = "8 GB") -> str`

Checks the inputs, `<ref>`, `<ref>.fai` and the known sites (required if there is a `Recalibrator`) and dbSNP, the microsatellite list, the CNVkit files, the GeneFuse gene list and the VEP cache directory if set, then writes `<workdir>/params.json` and returns its path. `cpus` and `memory` are used for every step. Nextflow's local executor refuses tasks that ask for more than the machine has.

```python
pipeline = Pipeline(ref_fasta="ref.fasta")
for m in ["bwa", "bwa2", "bowtie2"]:
    mapped = Mapper(library=m, input_step=reads, params={"read_groups": {"SM": "sample"}})
    for c in ["deepvariant", "haplotypecaller", "varscan_germline"]:
        pipeline.add(VariantCaller(library=c, germline=mapped))
config = pipeline.build(workdir="./workdir")
```

---

## PipelineRunner

```python
PipelineRunner(nextflow_path: str = None)
```

Finds `nextflow` on the PATH if no path is given (raises `NextflowNotFoundError` otherwise).

### `run_pipeline(pipeline_config, profile="docker", resume=True, work_dir=None, compare=False, truth_vcf=None) -> Path`

Runs `nextflow run nf/main.nf -params-file <config>` in the folder of the config file and returns the `results/` directory. Raises `PipelineExecutionError` if Nextflow fails.

| Argument | Description |
|----------|-------------|
| `profile` | `docker` or `singularity`. |
| `resume` | Pass `-resume` to reuse finished tasks. |
| `work_dir` | Nextflow work directory (default `work/` next to the config). |
| `compare` | Afterwards, compare each sample's VCFs into `results/comparison/<sample>/`. |
| `truth_vcf` | With `compare`, also compute precision/recall/F1 against this VCF. |

### `compare_results(results_dir, truth_vcf=None) -> Path`

The comparison step on its own, for a run that already finished. Writes `variant_counts.tsv`, `overlap_summary.json` and (with a truth VCF) `metrics_vs_truth.json` per sample.

---

## VariantComparator

```python
VariantComparator(variant_files: List[dict], bed_file: str = None)
```

Same input as COSAP's comparator: a list of `{"path", "caller", "mapper"}`. Each VCF is labelled `<mapper>_<caller>`. `bed_file` is accepted but not used.

### `VariantComparator.from_results(results_dir, sample=None)`

Builds the list from `results/variants.json`. With `sample`, only that sample's VCFs are used. Raises `ValueError` if two VCFs would get the same label (e.g. two samples both have `bwa_deepvariant`); pick a sample then. VCFs that came from a BAM input get the mapper label `bam`.

### Metrics

| Method | Output |
|--------|--------|
| `compute_statistics(output_dir)` | `variant_counts.tsv`: SNPs, indels, totals |
| `compute_overlap(output_dir)` | `overlap_summary.json`: pairwise shared/unique counts and Jaccard |
| `compute_metrics_vs_truth(truth_vcf, output_dir)` | `metrics_vs_truth.json`: TP, FP, FN, precision, recall, F1, for all variants and under `snps`/`indels`. Counts PASS calls with an alt genotype only (not DeepVariant's RefCall), splits multiallelic records first. Handles `chr1` vs `1` naming. |

### Plots

`draw_venn_diagram`, `draw_venn2_plot`, `draw_venn3_plot`, `draw_upset_plot`, `draw_similarity_plot`, `draw_precision_recall_plot(truth_vcf)`. Each takes an `output_file` (PNG).

### Other

- `get_variants()`: all variants as a DataFrame.
- `create_intersection_bed(query, output_file)`: export a set of variants as BED, e.g. `"bwa_deepvariant & ~bwa_haplotypecaller"`.

---

## params.json

What `build()` writes and `nf/main.nf` reads:

```json
{
  "version": "0.4.0",
  "outdir": "/path/workdir/results",
  "defaults": {"cpus": 4, "memory": "8 GB"},
  "references": {"fasta": "/refs/ref.fasta", "known_sites": ["/refs/dbsnp_138.hg19.vcf.gz"]},
  "inputs": {
    "sample": {"type": "fastq", "r1": "...", "r2": "..."}
  },
  "mapping": {
    "sample_bwa": {"input": "inputs/sample", "library": "bwa", "params": {"read_groups": {"SM": "sample"}}}
  },
  "variant_calling": {
    "sample_bwa_deepvariant": {"normal": "mapping/sample_bwa", "library": "deepvariant", "params": {}}
  }
}
```

Each stage (`trim`, `mapping`, `mdup`, `calibrate`, `quality_control`, `variant_calling`, `msi`, `cnv`, `genefusion`, `annotation`) maps step names to their settings. Steps refer to their inputs as `"stage/name"`. A step can also have its own `cpus` and `memory`, which override `defaults`.

---

## CLI

```bash
cosap-nx-run --config params.json [--profile docker] [--no-resume] [--work-dir DIR] [--compare] [--truth-vcf VCF]
```
