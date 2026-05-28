#!/bin/sh
##SBATCH --partition=zhao_a
##SBATCH --account=zhao_condo_bank
#SBATCH --partition=hpc_l40_a
#SBATCH --account=zhao_hotel_bank
#SBATCH --time=0-08:00
#SBATCH --mem=256G
#SBATCH --exclusive
##SBATCH --cpus-per-task=4
##SBATCH --error=orthomclx_combined_blast.out
##SBATCH --output=orthomclx_combined_blast.out
#SBATCH --error=orthomclx_287species_0513.out
#SBATCH --output=orthomclx_287species_0513.out

orthomclx="/ru-auth/local/home/jpeng/scratch/softwares/orthomclx/build/orthomclx"
#  --blast combined.mmseqs.tbl \
#$orthomclx --input compliantFasta \
$orthomclx --input longest_proteins/compliantFasta \
  --blast mmseqs \
  --species-list species.txt \
  --out run_287 \
  --pcut 50 \
  --ecut 1e-5 \
  --threads 36 \
  --run-mcl
