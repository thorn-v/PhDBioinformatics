#! /usr/bin/env bash

#SBATCH --job-name=SRAsetup
#SBATCH -A def-jpxu
#SBATCH --cpus-per-task=48  #can/should change to take advantage of whole node or max samples is lower than 48 
#SBATCH --time=12:00:00     #can change - depends on how many samples you have and how many reads per sample
#SBATCH --mem-per-cpu=4000    #can change - should be in multiples of 1000M though, not 1G
## ^ currently takes advantage of a whole node on cedar, may not need as much with lower amount of samples


module load sra-toolkit

mkdir -p SRAs
mkdir -p Raw_Fastqs

cd SRAs

downloadSRA() {
    # Download Script
    prefetch ${1}
    fasterq-dump ${1} -O ../Raw_Fastqs                   
    gzip ../Raw_Fastqs/${1}*        #gzip extracted fastq(s) - the * is important to keep
    echo "${1} complete"
}

export -f downloadSRA

# if your job runs out of time before finishing, add --resume before --joblog and re-run 
parallel -j ${SLURM_CPUS_PER_TASK} --joblog sras.log downloadSRA {} :::: ../SRR_Acc_List.txt


