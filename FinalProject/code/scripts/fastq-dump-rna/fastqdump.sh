#!/bin/bash
# the very first line is a special directive for Bash shell, do not remove
# lines that start with "#SBATCH" are special directives for Slurm
# other lines that start with "#" are comments
#SBATCH --job-name=fastqdump ## job name
#SBATCH -A JRANZ_LAB      ## use free partition
#SBATCH --nodes=1      ## use 1 node, don't ask for multiple
#SBATCH --ntasks=6      ## ask for 1 CPU
#SBATCH --mem-per-cpu=16G   ## ask for 1Gb memory per CPU
#SBATCH --time=72:00:00
#SBATCH --error=%x.%A.err  ## slurm error file, %x - job name, %A job id
#SBATCH --out=%x.%A.out   ## slurm output file, %x - job name, %A job id

# load module
module load sra-tools/3.0.0

# Download all SRA files listed in sra-list.txt
# Increase or remove the size limit here:
prefetch --max-size unlimited --option-file sra-list.txt

# prefetch --option-file sra-list.txt 

for data in SRR*; do fastq-dump --split-files -O $data $data/$data.sra; done
