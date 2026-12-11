#!/bin/bash
#SBATCH --job-name=ISO_hifiasm ## job name
#SBATCH -A JRANZ_LAB ## use free partition
#SBATCH --nodes=1      ## use 1 node, don't ask for multiple
#SBATCH --ntasks=5      ## ask for 1 CPU
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=6G   ## ask for 1Gb memory per CPU
#SBATCH --time=72:00:00
#SBATCH --error=%x.%A.err  ## slurm error file, %x - job name, %A job id
#SBATCH --out=%x.%A.out   ## slurm output file, %x - job name, %A job id

# Activate the environment or module containing hifiasm
mamba activate ee282

hifiasm -o ISO_Hifi.asm -t32 -l0 ISO_HiFi_Shukla2025.fasta.gz 2> ISO_HiFi.asm.log
