#!/bin/zsh
#SBATCH --job-name=yohad-julia
#SBATCH --output=output/output_%j.txt
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yotam.ohad+slurm@mail.huji.ac.il

echo $(which julia)
echo $(pwd)
julia --color=yes $1 $2
