# One image with every tool the pipeline needs except VEP
# (VEP uses the official ensemblorg/ensembl-vep image). Built and tested in CI.
FROM mambaorg/micromamba:1.5.10

LABEL org.opencontainers.image.title="ngs-variant-calling" \
      org.opencontainers.image.description="FastQC, BWA, samtools, bcftools, bedtools, GATK4, MultiQC + Python reporting" \
      org.opencontainers.image.source="https://github.com/shaswatverma/ngs-variant-calling-nextflow" \
      org.opencontainers.image.licenses="MIT"

COPY --chown=$MAMBA_USER:$MAMBA_USER envs/core.yml /tmp/core.yml
RUN micromamba install -y -n base -f /tmp/core.yml && \
    micromamba clean --all --yes

# make tools visible to non-login shells (Nextflow runs `bash .command.run`)
ENV PATH="/opt/conda/bin:${PATH}" \
    MPLBACKEND=Agg

RUN which bwa fastqc multiqc ps python && samtools --version > /dev/null && bcftools --version > /dev/null && bedtools --version && gatk --version
