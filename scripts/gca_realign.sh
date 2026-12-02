#!/usr/bin/env bash
# Re-align Gut Cell Atlas (Elmentaite 2021, E-MTAB-9543) libraries with STARsolo,
# counting the same reads exon-only (Gene) and intron-inclusive (GeneFull), to
# measure the intron-counting inflation per gene x cell type
# (notes/history/fig1_rebuild.md).
#
#   gca_realign.sh index                    build the STAR index (once)
#   gca_realign.sh strand <sample>          2M-read test, Forward vs Reverse
#   gca_realign.sh run <sample> <strand>    full STARsolo run
#
# Per-sample overrides (env): R2 / R1 = comma-separated cDNA / barcode FASTQs
# (default <sample>_S1_L001_R{2,1}_001.fastq.gz), WL = barcode whitelist
# (default 10x v2 737K), UMILEN (default 10). Williams 2021 gingiva (3' v3 with
# R1 trimmed to 26 bp): WL=3M-february-2018.txt UMILEN=10, SRA-dumped _3/_2 files.
#
# Reference: 10x refdata-gex-GRCh38-2020-A (what the GCA STARsolo run matched).
# Index uses a sparse suffix array (--genomeSAsparseD 2) to stay inside the
# /data/antxr2 disk budget. FASTQs: /data/antxr2/realign/fastq/<sample>/ (R1 =
# 16 bp barcode + 10 bp UMI, R2 = cDNA, 98 bp). Settings follow STARsolo's
# Cell Ranger-matching recipe; no cell filtering (cells are taken from the GCA
# annotation downstream).
set -euo pipefail
R=/data/antxr2/realign
STAR=$R/tools/STAR_2.7.11b/Linux_x86_64_static/STAR
REF=$R/ref/refdata-gex-GRCh38-2020-A
IDX=$R/ref/star_2.7.11b_sa2
WL=${WL:-$R/whitelist/737K-august-2016.txt}
UMILEN=${UMILEN:-10}
THREADS=${THREADS:-16}

common() {  # sample outdir strand [extra...]
  local s=$1 out=$2 strand=$3; shift 3
  local r2=${R2:-$R/fastq/$s/${s}_S1_L001_R2_001.fastq.gz} r1=${R1:-$R/fastq/$s/${s}_S1_L001_R1_001.fastq.gz}
  "$STAR" --runThreadN "$THREADS" --genomeDir "$IDX" \
    --readFilesIn "$r2" "$r1" \
    --readFilesCommand zcat --outSAMtype None --outFileNamePrefix "$out/" \
    --soloType CB_UMI_Simple --soloCBwhitelist "$WL" --soloCBstart 1 --soloCBlen 16 \
    --soloUMIstart 17 --soloUMIlen "$UMILEN" --soloBarcodeReadLength 0 --soloStrand "$strand" \
    --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIdedup 1MM_CR \
    --soloUMIfiltering MultiGeneUMI_CR --clipAdapterType CellRanger4 --outFilterScoreMin 30 \
    --soloCellFilter None "$@"
}

case "$1" in
  index)
    mkdir -p "$IDX"
    "$STAR" --runMode genomeGenerate --runThreadN "$THREADS" --genomeDir "$IDX" \
      --genomeFastaFiles "$REF/fasta/genome.fa" --sjdbGTFfile "$REF/genes/genes.gtf" \
      --sjdbOverhang 97 --genomeSAsparseD 2 --outFileNamePrefix "$IDX/"
    ;;
  strand)
    for st in Forward Reverse; do
      o=$R/out/$2/strand_$st; mkdir -p "$o"
      common "$2" "$o" "$st" --readMapNumber 2000000 --soloFeatures Gene
      echo "$st: $(grep -E 'Reads Mapped to Gene: Unique Gene' "$o/Solo.out/Gene/Summary.csv")"
    done
    ;;
  run)
    o=$R/out/$2/full; mkdir -p "$o"
    # GeneFull_Ex50pAS is STARsolo's Cell Ranger >= 7 include-introns counting
    # (what Tabula Sapiens and IBDverse used); GeneFull kept for comparison.
    common "$2" "$o" "$3" --soloFeatures Gene GeneFull_Ex50pAS GeneFull Velocyto
    gzip -f "$o"/Solo.out/*/raw/*.mtx "$o"/Solo.out/Velocyto/raw/*.mtx 2>/dev/null || true
    ;;
esac
