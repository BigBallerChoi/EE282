#!/bin/bash
#SBATCH --job-name=soloTE_rep1 ## job name
#SBATCH -A JRANZ_LAB ## use free partition
#SBATCH --nodes=1      ## use 1 node, don't ask for multiple
#SBATCH --ntasks=5      ## ask for 1 CPU
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=6G   ## ask for 1Gb memory per CPU
#SBATCH --time=72:00:00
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
  --bam /dfs10/bio/joshuc23/data/combinded/rep1/rep1_old/outs/gex_possorted_bam.bam \
  --teannotation /dfs10/bio/margasaa/w1118_TE-annotation_backup_sorted_Y.bed \
  --outputprefix w1118_rep1 \
  --outputdir /dfs10/bio/joshuc23/data/combinded/rep1/rep1 \
  --dual
