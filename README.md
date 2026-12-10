# NGS Germline Variant Calling Pipeline — Nextflow + Docker

![CI](https://github.com/shaswatverma/ngs-variant-calling-nextflow/actions/workflows/ci.yml/badge.svg)
![Nextflow](https://img.shields.io/badge/nextflow-DSL2%20%E2%89%A523.10-23aa62)
![Docker](https://img.shields.io/badge/run%20with-docker-0db7ed)
![GATK](https://img.shields.io/badge/GATK-4.6.1-blue)
![License](https://img.shields.io/badge/license-MIT-green)

> **Raw Illumina reads in, clinically-annotated and truth-benchmarked variants out.** A GATK Best-Practices germline SNV/indel pipeline written in Nextflow DSL2, containerised with Docker, tested in CI, and validated against the Genome in a Bottle truth set on real 1000 Genomes data.

```
FASTQ ─► FastQC ─► BWA-MEM ─► samtools sort/index ─► MarkDuplicates ─► BQSR
      ─► HaplotypeCaller (GVCF) ─► GenotypeGVCFs ─► hard filters ─► bcftools norm
      ─► Ensembl VEP + ClinVar ─► GIAB benchmark ─► MultiQC + report
```

---

## Headline results

Real data: **NA12878 / HG001**, 1000 Genomes high-coverage WGS (NYGC, NovaSeq, ERR3239334). Reads from **chr17:41.0–44.0 Mb** (3 Mb, includes **BRCA1**) were realigned to chr17 of GRCh38 and run through the full pipeline (`-profile test_full`).

| Metric | Value |
|---|---|
| Read pairs | 408,357 |
| Mean / median depth (MAPQ ≥ 20) | 33.7x / 34x |
| Target bases ≥ 20x | 95.7% |
| PASS variants | **4,587** (3,457 SNV · 576 ins · 554 del) |
| Ts/Tv (SNVs) | **2.26** (expected ~2.0–2.1 genome-wide, higher in gene-dense regions) |
| Het / hom-alt ratio | 1.06 |
| Genes with ≥1 variant | 138 |
| Wall time (8 cores, laptop) | **4 min 13 s** |

### Accuracy vs Genome in a Bottle (HG001 v4.2.1, 2.67 Mb of high-confidence sequence)

| Type | Truth | TP | FP | FN | Precision | Recall | F1 | GT concordance |
|---|---|---|---|---|---|---|---|---|
| **SNV** | 2,924 | 2,837 | 21 | 87 | **0.9927** | **0.9702** | **0.9813** | 0.9972 |
| **INDEL** | 481 | 480 | 1 | 1 | **0.9979** | **0.9979** | **0.9979** | 1.0000 |
| ALL | 3,405 | 3,317 | 22 | 88 | 0.9934 | 0.9742 | 0.9837 | 0.9976 |

![Benchmark](docs/images/NA12878_benchmark.png)

**Where the missed SNVs come from.** 77 of the 88 false negatives *were called* by HaplotypeCaller but then removed by the GATK hard filters (`MQ < 40`: 48, `SOR > 3`: 55, overlapping), and they cluster at **41.0–41.3 Mb, the KRTAP/KRT keratin cluster**, a block of near-identical segmental duplications where reads map with low MAPQ. This is the known trade-off of hard filtering: thresholds that remove artefacts genome-wide also remove real variants in paralogous sequence. With a cohort, VQSR or GATK's CNN scoring would recover most of these. The remaining 11 sit at sites with under 5 reads of MAPQ ≥ 20.

---

## Biological sanity check: BRCA1

The pipeline independently recovers the four common BRCA1 missense polymorphisms NA12878 is known to carry (heterozygous, on one haplotype). All four come back annotated by VEP on the MANE transcript (ENST00000357654) and flagged **Benign** by ClinVar:

| Gene | HGVSc | HGVSp | Genotype | Depth | ClinVar |
|---|---|---|---|---|---|
| BRCA1 | c.4837A>G | p.Ser1613Gly | 0/1 | 32 | Benign |
| BRCA1 | c.3548A>G | p.Lys1183Arg | 0/1 | 29 | Benign |
| BRCA1 | c.3113A>G | p.Glu1038Gly | 0/1 | 33 | Benign |
| BRCA1 | c.2612C>T | p.Pro871Leu  | 0/1 | 28 | Benign |

NA12878 is a healthy reference individual, so a clinical pipeline should report **no pathogenic BRCA1 variants**, and this one doesn't. Of the 306 calls that match a ClinVar record, 296 are Benign, 5 are Benign/Likely benign, 1 is Likely benign, 1 is VUS, 1 has conflicting classifications and 2 are "not provided".

### IGV: three heterozygous variants in BRCA1 exon 10

![IGV BRCA1](docs/images/igv_brca1_exon10.png)

*Tracks, top to bottom: Ensembl 113 gene model (BRCA1 on the minus strand), GIAB truth set, this pipeline's calls, and the BWA-MEM alignments (coloured by strand). p.Pro871Leu, p.Glu1038Gly and p.Lys1183Arg each show roughly half the reads carrying the alternate base, as expected for heterozygous calls. Every call lines up with a truth-set variant, and the read-level allele balance supports each genotype. Rendered with igv.js from the pipeline's output BAM and VCF.*

---

## More figures

**Coverage across the 3 Mb target.** The two dips are biology, not pipeline failures. At ~41.27 Mb is the KRTAP segmental duplication; at ~43.23 Mb is the RNU2 tandem-repeat array, where reads pile up but get MAPQ 0.

![Coverage](docs/images/NA12878_coverage.png)

**Predicted consequences (VEP).** As expected for germline variation, most variants are intronic or intergenic. 64 are protein-altering (HIGH/MODERATE impact).

![Consequences](docs/images/NA12878_consequences.png)

Full outputs from this run are in [`docs/results/`](docs/results): the [variant summary](docs/results/NA12878_summary.md), the [HIGH/MODERATE-impact table](docs/results/NA12878_high_moderate_impact.tsv), the [benchmark table](docs/results/NA12878.benchmark.tsv) and the [MultiQC report](docs/results/multiqc_report.html) (download it and open it in a browser).

---

## Pipeline

```mermaid
flowchart LR
    A[FASTQ pairs<br/>samplesheet.csv] --> B[FastQC]
    A --> C[BWA-MEM<br/>+ samtools sort]
    R[(Reference FASTA)] --> RI[bwa index · faidx · seq dict]
    RI --> C
    C --> D[samtools index]
    D --> E[GATK MarkDuplicates]
    E --> F{known sites?}
    F -- yes --> G[GATK BQSR<br/>BaseRecalibrator + ApplyBQSR]
    F -- no --> H
    G --> H[GATK HaplotypeCaller<br/>-ERC GVCF]
    H --> I[GenotypeGVCFs]
    I --> J[Hard filters<br/>SNP / INDEL thresholds]
    J --> K[bcftools: PASS,<br/>split multiallelics, left-align]
    K --> L[Ensembl VEP<br/>GFF3 + ClinVar]
    K --> M[GIAB benchmark<br/>precision / recall / F1]
    E --> S[samtools stats · depth]
    B & E & S & K & L --> Q[MultiQC]
    L & S & M --> P[Python report<br/>figures + tables]
```

| Step | Tool | Why |
|---|---|---|
| Read QC | FastQC 0.12.1 | Per-base quality, adapter and duplication checks before anything else |
| Alignment | BWA-MEM 0.7.18 (`-Y -K 1e8`) | Standard short-read aligner. `-K` makes output deterministic regardless of thread count; the read group is set for GATK |
| Sort / index | samtools 1.21 | Piped straight from BWA, so no unsorted SAM touches disk |
| Duplicates | GATK MarkDuplicates | PCR/optical duplicates inflate confidence in errors |
| BQSR | GATK BaseRecalibrator + ApplyBQSR | Corrects systematic quality-score bias using Mills/1000G indels and 1000G SNPs as known sites |
| Calling | GATK HaplotypeCaller → GenotypeGVCFs | Local de-novo assembly, best-in-class for indels. The GVCF path makes it cohort-ready |
| Filtering | GATK VariantFiltration | GATK-recommended hard filters, with separate thresholds for SNPs and indels |
| Normalise | bcftools norm | Splits multiallelics and left-aligns, so annotation and benchmarking compare like with like |
| Annotation | Ensembl VEP 113 (`--gff`) + ClinVar (`--custom`) | Offline. Transcript models come from Ensembl's GFF3, so there's no 15 GB cache download. HGVS c./p. comes from the reference |
| Benchmark | bcftools + `bin/benchmark_vcf.py` | Allele-exact comparison inside GIAB high-confidence regions |
| Reporting | MultiQC 1.25 + `bin/variant_report.py` | One QC report plus a Markdown summary, tables and figures |

---

## Quick start

**Requirements:** Nextflow ≥ 23.10 (Java 17) and Docker (or conda).

```bash
git clone https://github.com/shaswatverma/ngs-variant-calling-nextflow.git
cd ngs-variant-calling-nextflow

# 1. Bundled test (230 kb BRCA1 window, ~1 min, fully offline)
nextflow run main.nf -profile test,docker

# 2. Full showcase run (downloads ~120 MB of public data first)
bash scripts/prepare_data.sh data/          # needs samtools/bcftools/htslib, or run inside the image
nextflow run main.nf -profile test_full,docker
```

**Your own samples:**

```bash
nextflow run main.nf -profile docker \
    --input samplesheet.csv \
    --fasta GRCh38.fa \
    --intervals panel.bed \
    --known_sites mills.vcf.gz,dbsnp.vcf.gz \
    --vep_gff ensembl.gff3.gz \
    --clinvar_vcf clinvar.vcf.gz \
    --outdir results
```

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2
PATIENT_01,/data/P01_R1.fastq.gz,/data/P01_R2.fastq.gz
PATIENT_02,/data/P02_R1.fastq.gz,/data/P02_R2.fastq.gz
```

Run `nextflow run main.nf --help` for all options. Optional steps switch off cleanly: no `--known_sites` skips BQSR, no `--truth_vcf` skips benchmarking.

### Containers

| Profile | What runs |
|---|---|
| `docker` | `ghcr.io/shaswatverma/ngs-variant-calling-nextflow:1.0.0`, built from this repo's [`Dockerfile`](Dockerfile) (FastQC, BWA, samtools, bcftools, bedtools, GATK4, MultiQC, Python), plus the official `ensemblorg/ensembl-vep:release_113.0` image for annotation |
| `conda` | [`envs/core.yml`](envs/core.yml) + [`envs/vep.yml`](envs/vep.yml) |

To build the image locally instead of pulling it:

```bash
docker build -t ngs-variant-calling:dev .
nextflow run main.nf -profile test,docker --core_container ngs-variant-calling:dev
```

Every process carries a resource label (`process_low/medium/high`) capped by `--max_cpus`/`--max_memory`, so the same code runs on a laptop, a CI runner or an HPC node. Failed tasks with out-of-memory exit codes are retried with more memory.

---

## Continuous integration

On every push and pull request, [GitHub Actions](.github/workflows/ci.yml):

1. Runs the **pytest** unit tests for the benchmarking logic.
2. **Builds the Docker image** from the `Dockerfile`.
3. Runs the **whole pipeline** with `-profile test,docker` on the bundled BRCA1 data.
4. Checks that every key output exists, and **fails the build if SNV precision or recall drops below 0.95** (a regression guard for anyone editing the pipeline).

The bundled test currently scores SNV F1 0.997 and indel F1 1.000 (291 SNVs, 48 indels).

---

## Project structure

```
ngs-variant-calling-nextflow/
├── main.nf                        ← workflow: channels, wiring, optional steps
├── nextflow.config                ← params, profiles (docker/conda/test/test_full), run reports
├── conf/
│   ├── base.config                ← resource labels, retry strategy, max caps
│   ├── test.config                ← bundled 230 kb BRCA1 dataset (CI)
│   └── test_full.config           ← 3 Mb NA12878 showcase run
├── modules/local/                 ← one process per file (18 modules)
│   ├── bwa_mem_sort.nf, gatk_markduplicates.nf, gatk_bqsr.nf,
│   ├── gatk_haplotypecaller.nf, gatk_genotypegvcfs.nf, gatk_hardfilter.nf,
│   ├── ensemblvep.nf, benchmark_giab.nf, multiqc.nf, variant_report.nf, ...
├── bin/
│   ├── benchmark_vcf.py           ← precision / recall / F1 / GT concordance
│   └── variant_report.py          ← VEP CSQ parsing, figures, Markdown summary
├── scripts/
│   └── prepare_data.sh            ← downloads every public input (region-only)
├── envs/                          ← conda specs (also used to build the image)
├── Dockerfile
├── test-data/                     ← 6.8 MB, self-contained, used by CI
├── tests/test_benchmark.py        ← pytest unit tests
├── assets/                        ← MultiQC config, example samplesheet
├── docs/
│   ├── images/                    ← README figures + IGV snapshot
│   └── results/                   ← summary, tables and MultiQC from the showcase run
└── .github/workflows/ci.yml
```

---

## Data sources

| Input | Source |
|---|---|
| Reads | 1000 Genomes high-coverage NA12878 CRAM, [ERR3239334](https://www.ebi.ac.uk/ena/browser/view/ERR3239334) (NYGC, 2x150 bp NovaSeq) |
| Reference | chr17 of the GRCh38 1000G analysis set, fetched by its MD5 so it is byte-identical to the CRAM's reference |
| Known sites (BQSR) | GATK resource bundle: Mills & 1000G gold-standard indels, 1000G phase 1 high-confidence SNPs |
| Gene models | Ensembl release 113 GFF3 |
| Clinical significance | NCBI ClinVar (GRCh38 VCF) |
| Truth set | NIST Genome in a Bottle HG001 v4.2.1 benchmark VCF + high-confidence BED |

`prepare_data.sh` uses the CRAM index to download **only the ~16 MB of CRAM containers covering the target region** (out of a ~17 GB file), with retrying HTTP range requests. It stitches them into a valid local CRAM and decodes that back to paired FASTQ. Only the region slice of each other resource is fetched as well, via tabix range queries.

The bundled `test-data/` is a 230 kb window cut from the full run's inputs and final BAM, stored as its own contig, `chr17_42995000`. Add 42,995,000 to any test coordinate to get its GRCh38 position.

---

## Limitations & next steps

- **Regional, not whole-genome.** Only reads whose alignments fell in the target were extracted, so reads that truly belong to paralogous loci elsewhere are absent. This mostly affects segmental duplications such as KRTAP. A whole-genome run needs only a different `--fasta` and samplesheet.
- **Hard filters, not VQSR/CNN.** These are appropriate for a single sample. With ≥30 exomes or a WGS cohort, VQSR or `CNNScoreVariants` would recover most of the filtered KRTAP calls.
- **Benchmarking is allele-exact, not haplotype-aware.** `hap.py`/`vcfeval` can match complex indels that are written differently in the calls and the truth set, so the indel numbers here are, if anything, a slight underestimate.
- **Single-sample genotyping.** The GVCF path already exists; joint genotyping across samples (GenomicsDBImport) is the natural next step for cohorts.
- Possible additions: CNV/SV calling (e.g. Manta), coverage QC with mosdepth, and ACMG-style variant prioritisation.

---

## Reproducibility

- Tool versions are pinned in `envs/*.yml`, the Docker image and the VEP image tag.
- Every run writes a Nextflow execution report, timeline, trace and DAG to `<outdir>/pipeline_info/`.
- `-resume` reuses cached results after any change; only affected steps rerun.

The showcase numbers above came from the `conda` profile on a laptop (8 cores, 7 GB RAM, WSL2). CI runs the same pipeline with the `docker` profile.

## License

MIT, see [LICENSE](LICENSE).
