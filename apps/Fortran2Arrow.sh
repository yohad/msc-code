#!/bin/zsh
#SBATCH --job-name=yohad-F2A
#SBATCH --output=output.txt
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yotam.ohad+slurm@mail.huji.ac.il

echo $(which julia)
echo $(pwd)
julia --color=yes apps/Fortran2Arrow.jl $1
