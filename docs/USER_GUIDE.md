# COSAP-NX User Guide

How to build and run pipelines with COSAP-NX. For every argument, see the [API reference](API_REFERENCE.md).

---

## How it works

```
your script  →  params.json  →  nextflow run nf/main.nf  →  tools in containers  →  workdir/results/
```

1. In Python you create steps. Each step points at the step(s) it reads from, like in COSAP.
2. `Pipeline.build()` follows those links back to the inputs and writes `params.json`, which lists every step by stage.
3. `PipelineRunner.run_pipeline()` runs Nextflow on that file. Stages run in a fixed order (trim → mapping → mdup → calibrate → quality_control → variant_calling → msi → cnv → genefusion → annotation), and each stage can hold any number of steps.

Python doesn't know which tools exist. The workflow checks that before running anything and stops with a clear error if a tool isn't supported yet.

Before you start, activate the venv in `cosap-nx/`:

```bash
source venv/bin/activate
```

---

## Inputs

FASTQ pairs are a list of two `FastqReader`s:

```python
from cosap_nx import FastqReader, BamReader

reads = [
    FastqReader("/data/sample_R1.fastq.gz", read=1, name="sample"),
    FastqReader("/data/sample_R2.fastq.gz", read=2, name="sample"),
]
```

A BAM needs its index next to it:

```python
bam = BamReader("/data/sample.bam", name="sample")
```

The names are used to name everything downstream, so keep them short and unique. If a BAM and a FASTQ pair are the same sample, give them different names (e.g. `sample` and `sample_bam`). Otherwise `build()` stops because two inputs share a name.

---

## A single caller

```python
from cosap_nx import BamReader, VariantCaller, Pipeline, PipelineRunner

bam = BamReader("/data/sample.bam", name="sample")
caller = VariantCaller(library="deepvariant", germline=bam, params={"model_type": "WES"})

config = Pipeline(ref_fasta="/refs/ref.fasta").add(caller).build(workdir="./analysis")
PipelineRunner().run_pipeline(config)
```

The VCF ends up in `analysis/results/vcf/deepvariant/sample_deepvariant.vcf.gz`.

---

## From FASTQ

A `Mapper` needs a sample name in its read groups, as in COSAP:

```python
from cosap_nx import Mapper, VariantCaller, Pipeline

mapped = Mapper(library="bwa", input_step=reads, params={"read_groups": {"SM": "sample"}})
caller = VariantCaller(library="haplotypecaller", germline=mapped)

config = Pipeline(ref_fasta="/refs/ref.fasta").add(caller).build(workdir="./analysis")
```

You only need to add the caller. The mapper comes with it because the caller reads from it. The BAM is kept in `results/bam/bwa/sample_bwa.bam`.

The reference needs a BWA index for `bwa` (`bwa index ref.fasta`) a BWA-MEM2 index for `bwa2` (`bwa-mem2 index ref.fasta`) and a Bowtie2 index for `bowtie2` (`bowtie2-build ref.fasta ref.fasta`, so the index files sit next to the fasta).

---

## Several tools in one run

This is the main difference from a fixed pipeline: any number of mappers and callers can run side by side. Expand the combinations in Python, the same way COSAP's `DNAPipeline` does:

```python
pipeline = Pipeline(ref_fasta="/refs/ref.fasta")
for m in ["bwa", "bwa2", "bowtie2"]:
    mapped = Mapper(library=m, input_step=reads, params={"read_groups": {"SM": "sample"}})
    for c in ["deepvariant", "haplotypecaller", "varscan_germline"]:
        pipeline.add(VariantCaller(library=c, germline=mapped))

config = pipeline.build(workdir="./matrix")
```

This is one Nextflow run with nine calling steps. Each mapper runs once, and its BAM goes to all three callers.

---

## Tumor/normal

Somatic callers take both samples. The full COSAP preprocessing chain looks like this:

```python
from cosap_nx import Trimmer, Mapper, MDUP, Recalibrator, VariantCaller

def preprocess(reads, sample):
    mapped = Mapper(library="bwa", input_step=Trimmer(input_step=reads),
                    params={"read_groups": {"SM": sample}})
    return Recalibrator(input_step=MDUP(input_step=mapped))

mutect = VariantCaller(library="mutect", germline=preprocess(normal_reads, "normal"),
                       tumor=preprocess(tumor_reads, "tumor"))
```

The step waits until both samples are ready, then runs Mutect2 and FilterMutectCalls. Leave out `germline` for tumor-only calling. Without a normal, Mutect2 can't tell germline variants from somatic ones (COSAP gives it no germline resource or panel of normals either), so expect many more calls. Already aligned BAMs work too:

```python
mutect = VariantCaller(library="mutect2", germline=BamReader("normal.bam"), tumor=BamReader("tumor.bam"),
                       bed_file="regions.bed")
```

The filtered VCF keeps every call with its FILTER, so use the PASS calls (or the `snp_`/`indel_` files) for counts. The comparator counts every record, like COSAP's.

VarScan somatic works the same way with `library="varscan"`, but always needs the normal. Its VCF holds only the calls VarScan marks somatic; the germline, LOH and high-confidence (`.hc`) splits are in the same folder. SomaticSniper (`library="somaticsniper"`) and Strelka (`library="strelka"`) also need the normal. VarDict (`library="vardict"`) needs the normal and a `bed_file`; its VCF holds the calls VarDict marks somatic (use the PASS ones for counts), and its whole output, germline and LOH sites included, is next to it as `all_<name>.vcf.gz`. MuSE (`library="muse"`) needs the normal and a dbSNP VCF (bgzipped, with a `.tbi`) given to the pipeline as `Pipeline(dbsnp=...)`; it calls SNVs only. Octopus (`library="octopus"`) needs the normal; like VarDict, its VCF holds the calls Octopus flags somatic and its whole output, germline calls included, is next to it as `all_<name>.vcf.gz`. It is slow: about 35 min for 2 Mb of 30x WGS, on one core. Manta (`library="manta"`) calls structural variants: tumor-only it keeps Manta's `tumorSV`, as in COSAP, and with the normal its `somaticSV`; its candidate and diploid files are next to it.

The same chain works for germline callers too (it's COSAP's default germline pipeline):

```python
caller = VariantCaller(library="haplotypecaller", germline=preprocess(reads, "sample"))
```

BQSR needs known sites, given to the pipeline like the reference:

```python
pipeline = Pipeline(ref_fasta="/refs/ref.fasta",
                    known_sites=["/refs/dbsnp_138.hg19.vcf.gz", "/refs/Mills_and_1000G_gold_standard.indels.hg19.vcf.gz"])
```

Each needs a `.tbi` or `.idx` next to it. `Recalibrator(bed_file=...)` limits BQSR to the regions in the bed, and ApplyBQSR then writes only the reads inside them. `MDUP` removes duplicates by default, as in COSAP; `duplicate_handling_method="mark"` only flags them.

### Quality control

`QualityController` checks any BAM in the pipeline with mosdepth (coverage) or qualimap (bamqc HTML report):

```python
from cosap_nx import QualityController

mapped = preprocess(reads, "sample")
pipeline.add(QualityController(library="mosdepth", input_step=mapped, bed_file="regions.bed"))
pipeline.add(QualityController(library="qualimap", input_step=mapped, name="sample_qualimap"))
```

As in COSAP, a QC step takes its input's name, so the second one on the same BAM needs a `name`. With `bed_file`, mosdepth also reports coverage per region and qualimap the reads inside the regions. The reports go to `results/bamqc/<tool>/`; no other step can read them.

### Microsatellite instability

`MSICaller` runs MSIsensor-pro on a tumor/normal pair. It needs the reference's microsatellite list, made once with `msisensor-pro scan -d ref.fasta -o ref.list`:

```python
from cosap_nx import MSICaller

pipeline = Pipeline(ref_fasta="/refs/ref.fasta", msisensor_microsatellites="/refs/ref.list")
pipeline.add(MSICaller(library="msisensor", normal=BamReader("normal.bam"), tumor=BamReader("tumor.bam")))
```

`results/msi/msisensor/msi_<step>.txt` has the number of sites with enough coverage, how many are unstable, and their percentage (the MSI score). As with QC, no other step can read it.

### Copy number

`CNVCaller` runs CNVkit on a tumor/normal pair: `cnvkit.py batch`, then `cnvkit.py genemetrics` on the tumor's bin ratios. It needs a refFlat gene annotation (e.g. UCSC's `refFlat.txt`) and the reference's accessible regions, made once with `cnvkit.py access ref.fasta -s 5000 -o access-5kb.bed`:

```python
from cosap_nx import CNVCaller

pipeline = Pipeline(ref_fasta="/refs/ref.fasta", cnvkit_annotation="/refs/refFlat.txt", cnvkit_access="/refs/access-5kb.bed")
pipeline.add(CNVCaller(library="cnvkit", normal=BamReader("normal.bam"), tumor=BamReader("tumor.bam"), bed_file="targets.bed"))
```

With `bed_file` (an exome or panel's targets) CNVkit runs in its default hybrid mode; without one it runs `--method wgs`. `results/cnv/cnvkit/cnv_<step>.txt` lists the genes with a copy number change (gene, log2 ratio, depth, number of bins). `results/cnv/cnvkit/<step>/` has batch's files: bin ratios (`.cnr`), segments (`.cns`, `.call.cns`), coverages and the pooled reference (`reference.cnn`). As with QC and MSI, no other step can read them.

### Gene fusions

`GeneFusionCaller` runs GeneFuse on a sample's raw FASTQ pair, as COSAP does (not on trimmed reads or a BAM). It needs a gene list with the genes to check and their exons, e.g. `genes/cancer.hg38.csv` from GeneFuse's GitHub repository:

```python
from cosap_nx import GeneFusionCaller

reads = [FastqReader("tumor_R1.fastq.gz", read=1), FastqReader("tumor_R2.fastq.gz", read=2)]
pipeline = Pipeline(ref_fasta="/refs/ref.fasta", genefuse_cancer_gene_list="/refs/cancer.hg38.csv")
pipeline.add(GeneFusionCaller(library="genefuse", input_step=reads))
```

`results/gene_fusion/genefuse/gene_fusion_<step>.json` lists each fusion found (the two genes, the exon or intron and position of each side of the breakpoint, and the supporting reads); `gene_fusion_<step>.html` is the same as a report. No other step can read them.

### Annotation

`Annotator` runs Ensembl VEP on a variant caller's VCF, as COSAP does. It needs a VEP cache directory, the folder that holds `homo_sapiens/116_GRCh38/` after unpacking Ensembl's indexed cache tarball (`homo_sapiens_vep_116_GRCh38.tar.gz`, about 28 GB; only the chromosomes you need have to be unpacked). The cache's version should match VEP's (the container is release 116):

```python
from cosap_nx import Annotator

mutect = VariantCaller(library="mutect2", germline=normal, tumor=tumor)
pipeline = Pipeline(ref_fasta="/refs/ref.fasta", vep_cache="/refs/vep")
pipeline.add(Annotator(input_step=mutect, library="vep"))
```

`results/annotation/vep/annotated_<step>.tsv` is VEP's tab-separated table: one row per variant and transcript (or regulatory feature) it overlaps, with the consequence (`missense_variant`, `intron_variant`...), gene symbol, protein change, SIFT/PolyPhen, known variant IDs and population frequencies. VEP reads every record of the VCF, filtered ones too. No other step can read it, and an annotator can't read a gVCF.

---

## Comparing results

Pass `compare=True` to compare each sample's VCFs after the run:

```python
results = PipelineRunner().run_pipeline(config, compare=True, truth_vcf="/data/truth.vcf.gz")
```

This writes `results/comparison/<sample>/` with variant counts, pairwise overlap and Jaccard, and, with a truth VCF, precision/recall/F1. Pipelines are labelled `<mapper>_<caller>`, e.g. `bwa2_haplotypecaller`. Calls made straight from a BAM get the mapper label `bam`.

For plots, or to compare an older run, build the comparator from the results folder:

```python
from cosap_nx import VariantComparator

comparator = VariantComparator.from_results("./matrix/results", sample="sample")
comparator.draw_upset_plot(output_file="upset.png")
comparator.draw_similarity_plot(output_file="similarity.png")
comparator.draw_precision_recall_plot(truth_vcf="/data/truth.vcf.gz", output_file="pr.png")
```

You can also pass the VCFs by hand, as in COSAP: `VariantComparator(variant_files=[{"path": ..., "caller": ..., "mapper": ...}])`.

---

## Testing a pipeline without tools

`-stub-run` runs every step as a placeholder that only writes which inputs it got. This takes seconds and needs no containers, and it works for tools that aren't ported yet:

```bash
nextflow run nf/main.nf -params-file analysis/params.json -stub-run
```

Placeholder outputs go to `results/<stage>/`.

---

## Output

```
analysis/
  params.json
  work/                      Nextflow's task folders, can be deleted after a run
  results/
    fastq/fastp/             trimmed reads + fastp report
    bam/<mapper>/
    bam/mdup/                with the duplicate metrics
    bam/calibrate/           with the recalibration table
    bamqc/mosdepth/          coverage summary and distribution
    bamqc/qualimap/<step>/   qualimap HTML report and genome_results.txt
    msi/msisensor/           MSI score, with the per-site files
    cnv/cnvkit/              gene metrics, with batch's files in <step>/
    gene_fusion/genefuse/    fusions as JSON and HTML
    annotation/vep/          VEP tables
    vcf/<caller>/
    variants.json            every VCF with mapper, caller and sample
    comparison/<sample>/     with compare=True
    logs/
      trace_<time>.txt       one line per task, with time, CPU and memory
      report_<time>.html     one set per launch, so -resume keeps the earlier ones
      timeline_<time>.html
```

---

## Tips

- **Resources.** `build(cpus=..., memory=...)` sets the default for every step. Nextflow's local executor won't start a task that asks for more than the machine has. To give one step more, add `cpus`/`memory` to that step in `params.json`.
- **Resuming.** `run_pipeline()` passes `-resume` by default, so after a failure only the unfinished steps run again.
- **When something fails,** check the terminal output, then the newest `results/logs/trace_<time>.txt`, then `.nextflow.log` in the workdir.

---

## More

- [API reference](API_REFERENCE.md)
- [Setup](SETUP.md)
- `examples/` for runnable scripts on the chr20 test data
