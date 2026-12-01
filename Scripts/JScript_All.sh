#!/bin/bash

# Copy/paste this job script into a text file and submit with the command:

#    sbatch thefilename


#SBATCH --nodes=12   # Number of nodes to use

#SBATCH --ntasks-per-node=48   # Use 8 processor cores per node

#SBATCH --time=0-12:30:0   # Walltime limit (DD-HH:MM:SS)

#SBATCH --mem=150G   # Maximum memory per node

#SBATCH --job-name="GP"   # Job name to display in squeue 

#SBATCH --mail-user=blessing@iastate.edu   # Email address

#SBATCH --mail-type=BEGIN   # Send an email when the job starts

#SBATCH --mail-type=END   # Send an email when the job ends

#SBATCH --mail-type=FAIL   # Send an email if the job fails

#SBATCH --output="Combined_All_HO_%j.out"   # Job standard output file (%j will be replaced by the slurm job id) 

#SBATCH --error="Combined_All_HO_%j.error"   # Job standard error file (%j will be replaced by the slurm job id)



# LOAD MODULES, INSERT CODE, AND RUN YOUR PROGRAMS HERE

ml load r/4.5.1 

#Rscript  trbl_NDVI.R
#Rscript  trbl_PH.R
#Rscript  trbl_GYD.R
#Rscript  trbl_TKW.R
#Rscript  trbl_BM.R
#Rscript  trbl_MT.R
Rscript Combined_All_HO.R
