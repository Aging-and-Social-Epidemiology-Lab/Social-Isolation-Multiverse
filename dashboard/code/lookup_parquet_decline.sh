#!/bin/bash -l
#$ -P gly-ukb
#$ -N LookupDecline
#$ -j y
#$ -pe omp 8
#$ -l h_vmem=32G
#$ -l h_rt=12:00:00
#$ -o "/restricted/projectnb/gly-ukb/multiverse/dashboard/logs/lookup_decline.o"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/dashboard/logs/lookup_decline.e"

module load R/4.4.0

code_file="/restricted/projectnb/gly-ukb/multiverse/dashboard/code/lookup_parquet_decline.R"

echo "[INFO] Starting Lookup Table Build on $(hostname) at $(date)"
free -h
Rscript --vanilla "$code_file"
echo "[INFO] Finished at $(date)"
