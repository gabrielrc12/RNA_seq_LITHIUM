#!/bin/bash

# feature count script

module load miniconda/3.7 

# GFF/GTF file variable

GFF=$1

# Make output directory


mkdir -p ./features

for dir in */; do

	SAMPLENAME=$(basename $dir)

	if [ ! -d ${dir}alignment ]; then
	
		echo "$SAMPLENAME: Skipping: no alignment directory found."
		continue
	fi

	BAM_FILE=${dir}alignment/${SAMPLENAME}.sorted.bam
	OUT_COUNTS=../features/${SAMPLENAME}_features.tsv

	if [ ! -f $BAM_FILE ]; then
		echo "$SAMPLENAME: Skipping: sorted BAM file $BAM_FILE not found."
		continue
	fi

	# Run htseq-count
	echo "$SAMPLENAME: Counting features with htseq-count..."
	htseq-count \
		-f bam \
		-r pos \
		-s reverse \
		-m intersection-strict \
		-t exon \
		-i gene_id \
		-a 1 \
		-c $OUT_COUNTS \
		$BAM_FILE \
		$GFF

	echo "$SAMPLENAME Done. Output saved to $OUT_COUNTS."
	
	
	
