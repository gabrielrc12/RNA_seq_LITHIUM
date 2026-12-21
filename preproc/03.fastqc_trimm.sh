#!/bin/bash

#script to check quality of trimmed reads

module load fastqc/0.11.9

for dir in */; do

	# Make output directory
	
	mkdir -p ${dir}/fastqc_trimmed

	#Fastqc
	
	for file in ${dir}/trimmed/*fq.gz; do

		# If there is fastq
		
		if [  -f $file ]; then

			fastqc ${dir}/trimmed/*fq.gz  -o ${dir}/fastqc_trimmed
		else
			echo "Not fastq in $dir"
		fi
	done

	#Delete output directory if is empty
	
	if  [ -z  $(ls -A ${dir}/fastqc_trimmed) ]; then

		rmdir  ${dir}/fastqc_trimmed

	fi
done
