#! /usr/bin/env bash

#SBATCH --job-name=map&gvcf
#SBATCH --ntasks=1
#SBATCH --cpus-per-task 4 #haplotype caller can use up to 4, bwa can use more if needed
#SBATCH --mem-per-cpu=8000M #Needs to be 4G absolute min, realistically should be around 8G+ depending on depths.
#SBATCH --time=180 #can adjust depending on how big your genome is and how many reads you have - 180 is likely higher than needed for most fungal genomes
#SBATCH --array=1-??%100 # !! replace the ?? with the total number of samples you have (number of lines in your configfile). if you have less than 100 samples, remove the "%100"

## for use after download-trim-filter script

#config file for accessions
#should be a list of unique parts of file names for each sample - one per line, no header
config=~/scratch/PATH/TO/configfile.txt
# if your file is names something other than configfile.txt, then use your filename.

# get the accession from the list
ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $config)

#ref should be bwa index, samtools index, and gatk dict (have run housekeeping.sh)
#need to have accepted the gatk license agreement for this to work, otherwise it will fail with a license error

REF=~/PATH/TO/REF.fasta #### <<<---- put path to ref fasta here
chromList=~/PATH/TO/chroms.list ### add chrom list file here - should just have the chrom(s) or organelles you want to call for
mitoName="NameOfMitochondriaChrom" #change this to be your mito chrom NCBI ID (should be the first thing after > in the mito fasta)
wgsCutOff=0

## Variables ##
ploidy=1
qual=30
len=30

#---------------------------
#     Sanity Checks
#---------------------------
if [[ ! -e "${REF}" ]]; then
        echo "Reference file: ${REF} cannot be found, Please provide path to reference fasta"
        exit 1;
fi
if [[ -z "${ACC}" ]]; then
        echo "Accession: ${ACC} is blank, please try again."
        exit 1;
fi

#---------------------------------------------------------------------------
#                            Map & De-Dupe
#---------------------------------------------------------------------------

##### Mapping ######

mkdir -p MappedReads
R1=Trimmed/${ACC}_R1_trimmed.fastq.gz
R2=Trimmed/${ACC}_R2_trimmed.fastq.gz

module load picard
module load gatk
module load samtools
module load bwa

javamem=$((SLURM_MEM_PER_CPU*SLURM_CPUS_PER_TASK-2000)) #need to make sure there will be enough memory -
                                     #SLURM_MEM_PER_NODE reports in Mb so equivelent to total memory allocated less 2Gb to make sure enough extra space for Java. 
# TODO add check to make sure there is at least 2Gb of memory total
export JAVA_TOOL_OPTIONS="-Xmx${javamem}m"

# ensure that at least one of the reads files exist, if not exit the script to make debugging easier
if [[ ! -e "${R1}" && ! -e "${R2}" ]]; then  
        echo "Reads file ${R1} and ${R2}\tno reads files found - manually check it out ($(date +'%d/%m/%y %H+3:%M:%S'))"
        exit 1;
fi


if [[ ! -e "${R2}" ]]; then # If it is not paired reads
        #bam, w/ headers, exclude unmapped, include only greater len than $len (30 default), Skip alignments with MAPQ smaller than $qual (default 30), send unincluded to null
        #need to add readgroups (-R) or gatk complains (unless already multi-lane)
        bwa mem "${REF}" "${R1}" -t ${SLURM_CPUS_PER_TASK} \
                -R "@RG\tID:${ACC}\tSM:${ACC}" |\
                samtools view -b -h -F 4 -m ${len} -q ${qual} -U /dev/null |\
                samtools sort -o "MappedReads/${ACC}_sorted.bam" -
                
                # removes PCR duplicates, adds metrics file, outputs to new bam file
                java -jar $EBROOTPICARD/picard.jar MarkDuplicates \
                               -I "MappedReads/${ACC}_sorted.bam" \
                               -O "MappedReads/${ACC}_sorted-md.bam" \
                               -M "MappedReads/${ACC}-md_metrics.txt"

fi

if [[ -e "$R1" && -e "$R2" ]]; then # if paired

        bwa mem "${REF}" "${R1}" "${R2}" -t ${SLURM_CPUS_PER_TASK} \
                -R "@RG\tID:${ACC}\tSM:${ACC}" |\
                samtools view -b -h -F 4 -m ${len} -q ${qual} -U /dev/null |\
                samtools sort -o "MappedReads/${ACC}_sorted.bam" -
                
        java -jar "$EBROOTPICARD/picard.jar" MarkDuplicates \
                        -I "MappedReads/${ACC}_sorted.bam" \
                        -O "MappedReads/${ACC}_sorted-md.bam" \
                        -M "MappedReads/${ACC}-md_metrics.txt"

fi

# if the bam file doesn't exist, something went wrong with mapping or de-duping, exit the script to make debugging easier
if [[ ! -e "MappedReads/${ACC}_sorted-md.bam" ]]; then
        echo "Something went wrong with mapping or de-duping, check it out ($(date +'%d/%m/%y %H+3:%M:%S'))" 
        exit 1;
fi

samtools index "MappedReads/${ACC}_sorted-md.bam"

echo "Done Mapping / indexing"

##### Processing ######

# adds the header to the coverage file only if the file doesn't already exist (i.e. the first accession run)
( set -o noclobber; printf "#Accession\tchromosome\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n" > combined_full_coverages.txt )

# calculate coverage for the sample and append it to the combined coverage file
samtools coverage -H "MappedReads/${ACC}_sorted-md.bam" |\
        awk -v s=${ACC} '{print s "\t" $0}' >> combined_full_coverages.txt

## second quality checkpoint - if the read depth is too low there is no point in continuing 
# adding the +0.5 makes it round bc it will truncate the number to int so rounds
# only works when mito name is set correctly to the NCBI ID of the mito chrom in the reference fasta
mitoReadDepth=$(samtools depth -r ${mitoName} -a "MappedReads/${ACC}_sorted-md.bam" | awk '{sum+=$3} END {print int((sum/NR)+0.5)}')

echo "Average mitochondrial sequence depth for ${ACC} is ${mitoReadDepth} ($(date +"%Y-%m-%d %T"))" |\
        tee -a gvcfs_depts.info

###### Filtering #######
# only works if the mito chrom name is set correctly to the NCBI ID of the mito chrom in the 
# reference fasta and cutoff is set to a number greater than 0
if [[ $mitoReadDepth -lt ${wgsCutOff} ]]; then
        printf "${ACC}\t${mitoReadDepth}\n" |\
        tee -a removedAccessions.txt
        echo "Exiting Script, Depth Too Low at ${mitoReadDepth}!"
        exit 0
else
        echo "${ACC}" | tee -a keptAccessions.txt
fi
#---------------------------------------------------------------------------
#                            Initial GVCF
#---------------------------------------------------------------------------

###### Varient Calling ########
mkdir -p GVCFs

#TODO change this to scatter/gather option with SortVCF from gvcf_parallel.sh

# assumes gatk is in bin, if its not, manually set path here. !!!
gatk --java-options "-Xmx${javamem}m" HaplotypeCaller \
        -ERC GVCF \
        -L ${chromList} \
        -ploidy ${ploidy} \
        -R ${REF} \
        -I MappedReads/${ACC}_sorted-md.bam \
        -O GVCFs/${ACC}.g.vcf.gz 

if [[ -e GVCFs/${ACC}.g.vcf.gz ]]; then
        printf "${ACC}\tGVCFs/${ACC}.g.vcf.gz\n" | tee -a samples.map #needs to be printf for the \t to work
else
        echo "Something went wrong while making the GVCF - Check it out!"
fi
