#!/usr/bin/env bash
# =============================================================================
# Download every public input for the full showcase run (profile test_full).
#
#   reads      : NA12878 / HG001, 1000 Genomes high-coverage (NYGC, ~30x WGS,
#                ERR3239334), read pairs from chr17:41.0-44.0 Mb streamed out of
#                the remote CRAM and converted back to FASTQ
#   reference  : chr17 of the GRCh38 *analysis set* (the exact sequence the
#                1000G CRAM was aligned to and GIAB benchmarks against), pulled
#                by MD5 from the EBI CRAM reference registry
#   known sites: GATK resource bundle -- Mills & 1000G gold-standard indels,
#                1000G phase 1 high-confidence SNPs (for BQSR)
#   annotation : Ensembl 113 GFF3 (chr17) for offline VEP, ClinVar VCF
#   truth      : Genome in a Bottle HG001 v4.2.1 benchmark VCF + BED
#
# Only the target region is transferred (HTTP range requests), so the whole
# thing is ~120 MB. Needs: samtools, bcftools, htslib (bgzip/tabix), curl.
#
# Usage: bash scripts/prepare_data.sh [outdir=data] [region=chr17:41000000-44000000]
# =============================================================================
set -euo pipefail

OUT=${1:-data}
REGION=${2:-chr17:41000000-44000000}
CHR=${REGION%%:*}
START=$(echo "${REGION#*:}" | cut -d- -f1)
END=$(echo "${REGION#*:}" | cut -d- -f2)
PAD=100000
PSTART=$((START - PAD)); PEND=$((END + PAD))
THREADS=${THREADS:-4}

CRAM=https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram
REFGET=https://www.ebi.ac.uk/ena/cram/md5
BUNDLE=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0
MILLS=${BUNDLE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
G1K=${BUNDLE}/1000G_phase1.snps.high_confidence.hg38.vcf.gz
GFF=https://ftp.ensembl.org/pub/release-113/gff3/homo_sapiens/Homo_sapiens.GRCh38.113.chromosome.${CHR#chr}.gff3.gz
CLINVAR=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38
TRUTH_VCF=${GIAB}/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
TRUTH_BED=${GIAB}/HG001_GRCh38_1_22_v4.2.1_benchmark.bed

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
mkdir -p "$OUT"/{reads,reference,known_sites,annotation,truth}
OUT=$(cd "$OUT" && pwd)
cd "$OUT"

# keep only the header contig line for $CHR, so GATK's dictionary check passes
only_chr_header() { awk -v c="$CHR" '!/^##contig=/ || $0 ~ "ID="c","' ; }

# ------------------------------------------------------------- CRAM slice
# EBI's server intermittently refuses connections, which kills htslib's
# streaming reader mid-run. Instead, use the .crai index to fetch exactly the
# CRAM containers overlapping the region with retrying curl, and stitch them
# into a small but valid local CRAM: [file header] + [region containers] + [EOF].
fetch() { curl -fsSL --retry 20 --retry-all-errors --retry-delay 5 "$@"; }
CRAM_EOF='\x0f\x00\x00\x00\xff\xff\xff\xff\x0f\xe0\x45\x4f\x46\x00\x00\x00\x00\x01\x00\x05\xbd\xd9\x4f\x00\x01\x00\x06\x06\x01\x00\x01\x00\x01\x00\xee\x63\x01\x4b'

if [ ! -s reads/NA12878_R1.fastq.gz ] || [ ! -s reference/${CHR}.fa ]; then
    mkdir -p cram && cd cram
    [ -s full.crai ] || { log "CRAM index"; fetch -o full.crai "${CRAM}.crai"; }
    FIRST=$(zcat -f full.crai | awk 'NR==1 || $4<m {m=$4} END {print m}')
    [ -s header.bin ] || { log "CRAM header (${FIRST} bytes)"; fetch -r 0-$((FIRST - 1)) -o header.bin "$CRAM"; }
    { cat header.bin; printf "$CRAM_EOF"; } > header.cram
    REFID=$(samtools view -H header.cram | awk -v c="$CHR" '$1=="@SQ" {if ($2=="SN:"c && id=="") id=n; n++} END {print id}')
    M5=$(samtools view -H header.cram | awk -v c="$CHR" '$1=="@SQ" && $2=="SN:"c { for (i=3;i<=NF;i++) if ($i ~ /^M5:/) print substr($i,4) }')
    read -r C0 C1 < <(zcat -f full.crai | awk -v r="$REFID" -v s="$START" -v e="$END" '
        { off[NR]=$4 } $1==r && $2+$3>=s && $2<=e { if (lo=="" || $4<lo) lo=$4; if ($4>hi) hi=$4 }
        END { nxt=""; for (i in off) if (off[i]>hi && (nxt=="" || off[i]<nxt)) nxt=off[i]; print lo, nxt-1 }')
    if [ ! -s region.bin ]; then
        log "CRAM containers for ${REGION}: bytes ${C0}-${C1} ($(( (C1 - C0) / 1000000 )) MB)"
        fetch -r "${C0}-${C1}" -o region.bin "$CRAM"
    fi
    { cat header.bin region.bin; printf "$CRAM_EOF"; } > NA12878.region.cram
    cd "$OUT"
fi

# ----------------------------------------------------------------- reference
# chr17 of the GRCh38 analysis set, fetched by the MD5 recorded in the CRAM
# header -- guarantees the decoding reference is byte-identical
export REF_PATH=/nonexistent REF_CACHE="$OUT/.ref_cache/%2s/%2s/%s"
if [ ! -s reference/${CHR}.fa ]; then
    CACHE_FILE="$OUT/.ref_cache/${M5:0:2}/${M5:2:2}/${M5:4}"
    log "reference: ${CHR} GRCh38 analysis set (MD5 ${M5})"
    mkdir -p "$(dirname "$CACHE_FILE")"
    fetch "$REFGET/$M5" -o "$CACHE_FILE"
    [ "$(md5sum < "$CACHE_FILE" | cut -c1-32)" = "$M5" ] || { log "reference MD5 mismatch"; exit 1; }
    { echo ">${CHR}"; fold -w 60 "$CACHE_FILE"; } > reference/${CHR}.fa
    samtools faidx reference/${CHR}.fa
fi
printf '%s\t%s\t%s\n' "$CHR" "$START" "$END" > reference/target_region.bed

# --------------------------------------------------------------------- reads
if [ ! -s reads/NA12878_R1.fastq.gz ]; then
    log "reads: decoding ${REGION} -> paired FASTQ"
    samtools index cram/NA12878.region.cram
    samtools view -@ "$THREADS" -u -F 0x900 -T reference/${CHR}.fa cram/NA12878.region.cram "$REGION" \
        | samtools collate -@ "$THREADS" -u -O - tmp_collate \
        | samtools fastq -@ "$THREADS" -n \
            -1 reads/NA12878_R1.fastq.gz -2 reads/NA12878_R2.fastq.gz \
            -0 /dev/null -s /dev/null -c 6
fi
printf 'sample,fastq_1,fastq_2\nNA12878,%s/reads/NA12878_R1.fastq.gz,%s/reads/NA12878_R2.fastq.gz\n' "$OUT" "$OUT" > samplesheet.csv

# --------------------------------------------------------------- known sites
fetch_known() {  # url out
    log "known sites: $(basename "$1")"
    bcftools view -r "${CHR}:${PSTART}-${PEND}" "$1" \
        | only_chr_header | bgzip -c > "$2"
    tabix -f -p vcf "$2"
}
[ -s known_sites/mills_1000g_indels.vcf.gz ] || fetch_known "$MILLS" known_sites/mills_1000g_indels.vcf.gz
[ -s known_sites/1000g_phase1_snps.vcf.gz ]  || fetch_known "$G1K"   known_sites/1000g_phase1_snps.vcf.gz

# ---------------------------------------------------------------- annotation
if [ ! -s annotation/${CHR}.gff3.gz ]; then
    log "annotation: Ensembl 113 GFF3 for ${CHR}"
    curl -fsSL "$GFF" | gunzip -c \
        | grep -v '^#' \
        | awk -F'\t' -v OFS='\t' -v c="$CHR" 'NF==9 { $1=c; print }' \
        | sort -t$'\t' -k1,1 -k4,4n -k5,5n \
        | bgzip -c > annotation/${CHR}.gff3.gz
    tabix -f -p gff annotation/${CHR}.gff3.gz
fi
if [ ! -s annotation/clinvar_${CHR}.vcf.gz ]; then
    log "annotation: ClinVar (${CHR#chr}:${PSTART}-${PEND})"
    echo "${CHR#chr} ${CHR}" > chr_rename.txt
    bcftools view -r "${CHR#chr}:${PSTART}-${PEND}" "$CLINVAR" -Ou \
        | bcftools annotate --rename-chrs chr_rename.txt -Ou \
        | bcftools view -Oz -o annotation/clinvar_${CHR}.vcf.gz
    tabix -f -p vcf annotation/clinvar_${CHR}.vcf.gz
    rm -f chr_rename.txt
fi

# --------------------------------------------------------------------- truth
if [ ! -s truth/HG001_${CHR}_region.vcf.gz ]; then
    log "truth: GIAB HG001 v4.2.1"
    bcftools view -r "$REGION" "$TRUTH_VCF" | only_chr_header | bgzip -c > truth/HG001_${CHR}_region.vcf.gz
    tabix -f -p vcf truth/HG001_${CHR}_region.vcf.gz
    curl -fsSL "$TRUTH_BED" \
        | awk -F'\t' -v OFS='\t' -v c="$CHR" -v s="$START" -v e="$END" \
            '$1==c && $3>s && $2<e { if ($2<s) $2=s; if ($3>e) $3=e; print $1,$2,$3 }' \
        > truth/HG001_${CHR}_region.bed
fi

rm -rf tmp_collate* cram "$OUT/.ref_cache" "$OUT"/*.tbi "$OUT"/*.crai 2>/dev/null || true
log "done. Inputs in $OUT:"
find "$OUT" -type f -not -path '*/.ref_cache/*' -exec ls -lh {} \; | awk '{print "  " $5 "\t" $9}' >&2
