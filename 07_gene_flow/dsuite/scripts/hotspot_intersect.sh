#!/bin/bash
# Intersect top-1% f_dM hotspot windows with gene annotation -> candidate genes
# usage: hotspot_intersect.sh <gene_loc.tsv> <outdir> <label>
set -eo pipefail
GENELOC="$1"; OUTDIR="$2"; LABEL="$3"
BEDTOOLS=${BEDTOOLS:-bedtools}

GENEBED="$OUTDIR/genes.bed"
if [ ! -s "$GENEBED" ]; then
  awk '{ id=$4; sub(/^ID=/,"",id); sub(/;.*/,"",id);
         if($1 ~ /^DH[0-9][0-9]$/) print $1"\t"$2"\t"$3"\t"id }' "$GENELOC" \
    | sort -k1,1 -k2,2n > "$GENEBED"
fi

shopt -s nullglob
for bed in "$OUTDIR"/${LABEL}_hot_*.bed; do
  tag=$(basename "$bed" .bed)
  sort -k1,1 -k2,2n "$bed" > "$bed.sorted"
  out="$OUTDIR/${tag}_genes.tsv"
  echo -e "gene_id\tchr\tstart\tend\tn_hot_windows\tmax_fdM\ttrios" > "$out"
  "$BEDTOOLS" intersect -a "$GENEBED" -b "$bed.sorted" -wa -wb \
    | awk -F'\t' '{
        g=$4; cnt[g]++; chr[g]=$1; s[g]=$2; e[g]=$3;
        f=$8+0; if(!(g in mx) || f>mx[g]) mx[g]=f;
        t=$9; if(index(","tr[g]",", ","t",")==0) tr[g]=(tr[g]==""?t:tr[g]","t);
      } END{ for(g in cnt) printf "%s\t%s\t%s\t%s\t%d\t%s\t%s\n",g,chr[g],s[g],e[g],cnt[g],mx[g],tr[g] }' \
    | sort -t$'\t' -k6,6 -gr >> "$out"
  rm -f "$bed.sorted"
  ng=$(($(wc -l < "$out")-1))
  echo "  $tag -> $ng candidate genes ($out)"
done
echo "DONE hotspot intersect for $LABEL"
