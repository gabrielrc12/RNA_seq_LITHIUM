#!/bin/bash

# script to align reads to reference genome and process the alignment files

module load hisat2/2.1.0
module load samtools/1.9


# path to the reference genome indexes

INDEXGENOME="/home/icarpio/scratch/gabriel/GRCh38_r112/genome_index"



for dir in */; do

	if [ -d $dir/trimmed ]; then
	
	
	 # Make output directory

		mkdir -p $dir/alignment

		SAMNAME=$( basename $dir )
		
	# Alignment
		
		echo "$SAMNAME: Running HISAT2 alignment..."

		hisat2  --rna-strandness RF \
			-q \
 			-k 1 \
			-x $INDEXGENOME \
			-1 $dir/trimmed/*1_paired.fq.gz \
			-2 $dir/trimmed/*2_paired.fq.gz \
			-S $dir/alignment/${SAMNAME}.sam \
			2> $dir/alignment/${SAMNAME}_alignment.txt  #alignment report 
			
	# Convert SAM to BAM
	
		echo "$SAMNAME: Converting SAM to BAM..."
		
		samtools view -b  ${dir}alignment/${SAMNAME}.sam > ${dir}alignment/${SAMNAME}.bam 
		
		rm ${dir}alignment/${SAMNAME}.sam
		
	# Sort BAM files
	
		echo "$SAMNAME: Sorting BAM file..."

		samtools  sort -o  ${dir}alignment/${SAMNAME}.sorted.bam  ${dir}alignment/${SAMNAME}.bam
		
	# Index BAM files
		
		echo "$SAMNAME Indexing sorted BAM file..."

		samtools index  ${dir}alignment/${SAMNAME}.sorted.bam -o ${dir}/${SAMNAME}.bam.bai
		
		echo "$SAMNAME: Done."

	else 
		echo "$dir has no trimmed directory"

	fi
done



