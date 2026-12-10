#!/usr/bin/env nextflow
/*
 * ngs-variant-calling-nextflow
 * ----------------------------------------------------------------------------
 * Germline short-variant discovery (SNVs + indels) following GATK Best Practices:
 *
 *   FASTQ -> FastQC -> BWA-MEM -> samtools sort/index -> MarkDuplicates
 *         -> [BQSR] -> HaplotypeCaller (GVCF) -> GenotypeGVCFs -> hard filters
 *         -> bcftools norm/stats -> VEP (+ ClinVar) -> [GIAB benchmark]
 *         -> MultiQC + summary report
 */
nextflow.enable.dsl = 2

include { SAMTOOLS_FAIDX          } from './modules/local/samtools_faidx'
include { GATK_CREATESEQDICT      } from './modules/local/gatk_createseqdict'
include { BWA_INDEX               } from './modules/local/bwa_index'
include { FASTQC                  } from './modules/local/fastqc'
include { BWA_MEM_SORT            } from './modules/local/bwa_mem_sort'
include { SAMTOOLS_INDEX          } from './modules/local/samtools_index'
include { GATK_MARKDUPLICATES     } from './modules/local/gatk_markduplicates'
include { GATK_BQSR               } from './modules/local/gatk_bqsr'
include { SAMTOOLS_STATS          } from './modules/local/samtools_stats'
include { GATK_HAPLOTYPECALLER    } from './modules/local/gatk_haplotypecaller'
include { GATK_GENOTYPEGVCFS      } from './modules/local/gatk_genotypegvcfs'
include { GATK_HARDFILTER         } from './modules/local/gatk_hardfilter'
include { BCFTOOLS_NORM_STATS     } from './modules/local/bcftools_norm_stats'
include { ENSEMBLVEP              } from './modules/local/ensemblvep'
include { BGZIP_TABIX             } from './modules/local/bgzip_tabix'
include { BENCHMARK_GIAB          } from './modules/local/benchmark_giab'
include { MULTIQC                 } from './modules/local/multiqc'
include { VARIANT_REPORT          } from './modules/local/variant_report'

// relative samplesheet paths: try the launch directory first, then the pipeline directory
def resolvePath(String p) {
    def f = file(p)
    if (f.exists()) return f
    def g = file("${projectDir}/${p}")
    if (g.exists()) return g
    error "FASTQ not found: ${p}"
}

def helpMessage() {
    log.info """
    ngs-variant-calling-nextflow v${workflow.manifest.version}
    =============================================================
    Usage:
      nextflow run main.nf -profile test,docker
      nextflow run main.nf -profile docker --input samplesheet.csv --fasta ref.fa [options]

    Required:
      --input            CSV with columns: sample,fastq_1,fastq_2
      --fasta            Reference genome FASTA (uncompressed)

    Optional:
      --intervals        BED file restricting variant calling (recommended for panels / regions)
      --known_sites      Comma-separated bgzipped+indexed VCFs for BQSR (BQSR skipped if empty)
      --vep_gff          bgzipped + tabix-indexed GFF3 for offline VEP annotation
      --clinvar_vcf      bgzipped + tabix-indexed ClinVar VCF (VEP --custom annotation)
      --truth_vcf        GIAB truth VCF for benchmarking (needs --truth_bed)
      --truth_bed        GIAB high-confidence regions BED
      --outdir           Output directory [${params.outdir}]
    """.stripIndent()
}

workflow {

    if (params.help) { helpMessage(); exit 0 }
    if (!params.input) { error "Missing --input samplesheet. Run with --help for usage." }
    if (!params.fasta) { error "Missing --fasta reference. Run with --help for usage." }

    log.info """
    =============================================================
     NGS variant calling  |  ${workflow.manifest.version}
    =============================================================
     input        : ${params.input}
     fasta        : ${params.fasta}
     intervals    : ${params.intervals ?: 'whole reference'}
     BQSR         : ${params.known_sites ? 'yes' : 'skipped (no --known_sites)'}
     VEP GFF      : ${params.vep_gff ?: 'not provided'}
     ClinVar      : ${params.clinvar_vcf ?: 'not provided'}
     benchmark    : ${params.truth_vcf ? 'GIAB truth set' : 'skipped'}
     outdir       : ${params.outdir}
     profile      : ${workflow.profile}
    =============================================================
    """.stripIndent()

    // ---------------------------------------------------------------- inputs
    ch_reads = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample || !row.fastq_1 || !row.fastq_2) {
                error "Samplesheet row is missing sample/fastq_1/fastq_2: ${row}"
            }
            def meta = [id: row.sample]
            tuple(meta, [resolvePath(row.fastq_1), resolvePath(row.fastq_2)])
        }

    ch_fasta     = Channel.value(file(params.fasta, checkIfExists: true))
    ch_intervals = params.intervals ? Channel.value(file(params.intervals, checkIfExists: true)) : Channel.value([])

    // ------------------------------------------------------- reference prep
    SAMTOOLS_FAIDX(ch_fasta)
    GATK_CREATESEQDICT(ch_fasta)
    BWA_INDEX(ch_fasta)

    ch_fai   = SAMTOOLS_FAIDX.out.fai
    ch_dict  = GATK_CREATESEQDICT.out.dict
    ch_index = BWA_INDEX.out.index

    // ------------------------------------------------------------- read QC
    FASTQC(ch_reads)

    // ------------------------------------------- alignment + BAM processing
    BWA_MEM_SORT(ch_reads, ch_index, ch_fasta)
    SAMTOOLS_INDEX(BWA_MEM_SORT.out.bam)
    GATK_MARKDUPLICATES(SAMTOOLS_INDEX.out.bam_bai)

    if (params.known_sites) {
        def known_files = params.known_sites.tokenize(',').collect { file(it.trim(), checkIfExists: true) }
        def known_index = known_files.collect { file("${it}.tbi", checkIfExists: true) }
        GATK_BQSR(
            GATK_MARKDUPLICATES.out.bam_bai,
            ch_fasta, ch_fai, ch_dict,
            Channel.value(known_files), Channel.value(known_index),
            ch_intervals
        )
        ch_analysis_bam = GATK_BQSR.out.bam_bai
        ch_bqsr_report  = GATK_BQSR.out.table.map { meta, table -> table }
    } else {
        ch_analysis_bam = GATK_MARKDUPLICATES.out.bam_bai
        ch_bqsr_report  = Channel.empty()
    }

    SAMTOOLS_STATS(ch_analysis_bam, ch_fasta, ch_intervals)

    // ----------------------------------------------------- variant calling
    GATK_HAPLOTYPECALLER(ch_analysis_bam, ch_fasta, ch_fai, ch_dict, ch_intervals)
    GATK_GENOTYPEGVCFS(GATK_HAPLOTYPECALLER.out.gvcf, ch_fasta, ch_fai, ch_dict, ch_intervals)
    GATK_HARDFILTER(GATK_GENOTYPEGVCFS.out.vcf, ch_fasta, ch_fai, ch_dict)
    BCFTOOLS_NORM_STATS(GATK_HARDFILTER.out.vcf, ch_fasta, ch_fai)

    // ---------------------------------------------------------- annotation
    ch_gff     = params.vep_gff     ? Channel.value([file(params.vep_gff, checkIfExists: true), file("${params.vep_gff}.tbi", checkIfExists: true)]) : Channel.value([[], []])
    ch_clinvar = params.clinvar_vcf ? Channel.value([file(params.clinvar_vcf, checkIfExists: true), file("${params.clinvar_vcf}.tbi", checkIfExists: true)]) : Channel.value([[], []])

    ENSEMBLVEP(BCFTOOLS_NORM_STATS.out.vcf, ch_fasta, ch_fai, ch_gff, ch_clinvar)
    BGZIP_TABIX(ENSEMBLVEP.out.vcf)

    // ----------------------------------------------------------- benchmark
    if (params.truth_vcf && params.truth_bed) {
        ch_truth = Channel.value([
            file(params.truth_vcf, checkIfExists: true),
            file("${params.truth_vcf}.tbi", checkIfExists: true),
            file(params.truth_bed, checkIfExists: true)
        ])
        BENCHMARK_GIAB(BCFTOOLS_NORM_STATS.out.vcf, ch_truth, ch_fasta, ch_fai, ch_intervals)
        ch_benchmark = BENCHMARK_GIAB.out.metrics
    } else {
        ch_benchmark = BCFTOOLS_NORM_STATS.out.vcf.map { meta, vcf, tbi -> [meta, []] }
    }

    // ------------------------------------------------------------- reports
    ch_multiqc = Channel.empty()
        .mix(FASTQC.out.zip.map { meta, f -> f })
        .mix(GATK_MARKDUPLICATES.out.metrics.map { meta, f -> f })
        .mix(SAMTOOLS_STATS.out.stats.map { meta, f -> f })
        .mix(BCFTOOLS_NORM_STATS.out.stats.map { meta, f -> f })
        .mix(ENSEMBLVEP.out.stats.map { meta, f -> f })
        .mix(ch_bqsr_report)
        .collect()

    MULTIQC(ch_multiqc, file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true))

    ch_report_in = BGZIP_TABIX.out.vcf
        .join(SAMTOOLS_STATS.out.depth)
        .join(ch_benchmark)

    VARIANT_REPORT(ch_report_in)
}

workflow.onComplete {
    log.info(workflow.success
        ? "\nPipeline completed in ${workflow.duration}. Results: ${params.outdir}\n"
        : "\nPipeline failed. Check .nextflow.log and the failing task's work directory.\n")
}
