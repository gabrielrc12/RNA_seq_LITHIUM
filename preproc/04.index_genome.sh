#!/bin/bash

# script to index reference genome

module load hisat2/2.1.0

REFGENOME=$1

OUTDIR=$2 

hisat2-build $REFGENOME $OUTDIR 
