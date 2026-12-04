#!/bin/bash
#SBATCH --job-name=soloTE_rep4 ## job name
#SBATCH -A JRANZ_LAB ## use free partition
#SBATCH --nodes=1      ## use 1 node, don't ask for multiple
#SBATCH --ntasks=5      ## ask for 1 CPU
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=6G   ## ask for 1Gb memory per CPU
#SBATCH --time=120:00:00
#SBATCH --error=%x.%A.err  ## slurm error file, %x - job name, %A job id
#SBATCH --out=%x.%A.out   ## slurm output file, %x - job name, %A job id
# load module


cd /dfs10/bio/joshuc23/SoloTE-main
module load anaconda/2024.06
source activate SamtoolsTest
module load python
module load bedtools2/2.30.0
module load R

python SoloTE_pipeline.py \
  --threads 4 \
  --bam /dfs10/bio/joshuc23/data/combinded/rep4/rep4_old/outs/gex_possorted_bam.bam \
  --teannotation /dfs10/bio/margasaa/w1118_TE-annotation_backup_sorted_Y.bed \
  --outputprefix w1118_rep4 \
  --outputdir /dfs10/bio/joshuc23/data/combinded/rep4/rep4 \
  --dual

