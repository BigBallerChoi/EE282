#!/bin/bash
#SBATCH --job-name=cellranger_arc_rep4
#SBATCH --output=cellranger_arc_rep4.out
#SBATCH --error=cellranger_arc_rep4.err
#SBATCH --time=144:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --nodes=1
#SBATCH -A JRANZ_LAB

# Load Cell Ranger module
module load cellranger-arc/2.0.2

cd /dfs10/bio/joshuc23/data/combinded/rep4
cellranger-arc count --id=rep4 \
                       --reference=/dfs10/bio/joshuc23/data/combinded/reference/w1118 \
                       --libraries=/dfs10/bio/joshuc23/data/combinded/rep4/rep4_library.csv \
                       --localcores=16 \
                       --localmem=64
