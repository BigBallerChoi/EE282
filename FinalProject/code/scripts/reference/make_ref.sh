#!/bin/bash
#SBATCH --job-name=make_reference
#SBATCH --output=make_reference.out
#SBATCH --error=make_reference.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --nodes=1
#SBATCH -A JRANZ_LAB

#load cellranger-arc
module load cellranger-arc/2.0.2

#makes references
cellranger-arc mkref --config=/dfs10/bio/joshuc23/data/combinded/reference/w1118.config
