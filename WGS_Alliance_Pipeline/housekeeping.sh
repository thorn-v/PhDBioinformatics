#! /usr/bin/env bash

#SBATCH --job-name=housekeeping
#SBATCH -A def-jpxu
#SBATCH --time=00:30:00     #can change
#SBATCH --mem=1G #can change

#!! reference file needs to NOT be gzipped (samtools will not work on gzipped files)
REF=PATH/TO/FASTA/REF.fasta
# The reference file can be downloaded from NCBI before running this script.
# Find the ftp option for the reference sequence for your organism of interest.
# Then use rsync and copy the fpt url and replace "https://" with "rsync://"
# when using the rsync command. For example for A. fumigatus Af290: 

# rsync -rv rsync://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/655/GCF_000002655.1_ASM265v1/ .

module load bwa
module load samtools
module load picard

bwa index ${REF}
# reminder samtools only works on non-gzipped files
samtools faidx ${REF}
java -jar $EBROOTPICARD/picard.jar CreateSequenceDictionary \
      R=${REF}

# Create Chromosome List with all the chromosomes in the reference fasta file.
# adjust the contents to limit downstream variant calling to only the
# chromosome(s) you want to call for.
grep "^>" ${REF} | cut -d " " -f 1 | sed -e 's/>//g' > chroms.list
# other scripts assume you have this chroms.list file
