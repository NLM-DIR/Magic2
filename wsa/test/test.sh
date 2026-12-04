#!/bin/bash

MAGIC2=./bin.LINUX_4_OPT/magic2

wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/945/GCF_000002945.2_ASM294v3/GCF_000002945.2_ASM294v3_genomic.fna.gz
gzip -d GCF_000002945.2_ASM294v3_genomic.fna.gz

$MAGIC2 --createIndex pombe -t GCF_000002945.2_ASM294v3_genomic.fna
[[ -f pombe/cws.sortali.0 ]] || { echo "Error creating genome index" >&2; exit 1; }

$MAGIC2 -x pombe -i SRR1561624 -o out --sam --maxGB 0.1
[[ -f out/runX.sam ]] || { echo "Output SAM files not found" >&2; exit 1; }
