#!/bin/bash
#SBATCH -N 1
#SBATCH -c 12
#SBATCH --output=log/Log_%x.out
#SBATCH --mem=512G
#SBATCH --time=2:00:00
#SBATCH --mail-user=tsb31@pitt.edu
#SBATCH --mail-type=BEGIN,END,FAIL,TIMEOUT
#SBATCH --partition=smp

module load r/4.6.0

# run the build script
Rscript build_Context.R
