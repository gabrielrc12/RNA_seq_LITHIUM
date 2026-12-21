#!/bin/bash

#script to trim the reads

module load java/8.0.77
module load trimmomatic/0.39

for dir in */; do
	
	mkdir -p  $dir/trimmed

	#Trimmomatic

	java -jar /usr/local/trimmomatic/0.39/trimmomatic-0.39.jar PE \
    	-phred33 \
    	-trimlog ${dir}/trimmed/trimlog.txt \
    	${dir}*_1.fq.gz \
    	${dir}*_2.fq.gz \
    	${dir}/trimmed/$(basename $dir)_1_paired.fq.gz \
    	${dir}/trimmed/$(basename $dir)_1_unpaired.fq.gz \
    	${dir}/trimmed/$(basename $dir)_2_paired.fq.gz \
    	${dir}/trimmed/$(basename $dir)_2_unpaired.fq.gz \
    	#LEADING:3 \
    	#TRAILING:3 \
	ILLUMINACLIP:adapters.fa:2:30:10 \
    	SLIDINGWINDOW:4:20 \
    	MINLEN:50

		#If output directory is empty
			
       if [ -z $( ls -A $dir/trimmed) ]; then

		rmdir $dir/trimmed

       fi
done
