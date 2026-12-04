#!/bin/bash
#SBATCH --job-name=cellranger_arc_rep3
#SBATCH --output=cellranger_arc_rep3.out
#SBATCH --error=cellranger_arc_rep3.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --nodes=1
#SBATCH -A JRANZ_LAB

# Load Cell Ranger module
module load cellranger-arc/2.0.2

cd /dfs10/bio/joshuc23/data/combinded/rep3
cellranger-arc count --id=rep3 \
                       --reference=/dfs10/bio/joshuc23/data/combinded/reference/w1118 \
                       --libraries=/dfs10/bio/joshuc23/data/combinded/rep3/rep3_library.csv \
                       --localcores=16 \
                       --localmem=64
