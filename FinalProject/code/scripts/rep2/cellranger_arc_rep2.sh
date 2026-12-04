#!/bin/bash
#SBATCH --job-name=cellranger_arc_rep2
#SBATCH --output=cellranger_arc_rep2.out
#SBATCH --error=cellranger_arc_rep2.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --nodes=1
#SBATCH -A JRANZ_LAB

# Load Cell Ranger module
module load cellranger-arc/2.0.2

cd /dfs10/bio/joshuc23/data/combinded/rep2
cellranger-arc count --id=rep2 \
                       --reference=/dfs10/bio/joshuc23/data/combinded/reference/w1118 \
                       --libraries=/dfs10/bio/joshuc23/data/combinded/rep2/rep2_library.csv \
                       --localcores=16 \
                       --localmem=64
