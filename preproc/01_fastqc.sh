#!/bin/bash

# script to check the quality of the raw reads

module load fastqc/0.11.9

for dir in */; do

	#Make the output directory

	mkdir -p ${dir}/fastqc

	#Fastqc

	for file in ${dir}*fq.gz; do

		#If there is fastq

		if [  -f $file ]; then

			fastqc ${dir}*fq.gz  -o ${dir}/fastqc
		else
			echo "Not fastq in $dir"
		fi
	done

	#Delete output directory if is empty

	if  [ -z $( ls -A {dir}/fastqc ) ]; then

	rmdir  ${dir}/fastqc

	fi
done
