#! /usr/bin/env bash

#SBATCH --job-name=inital_array
#SBATCH --ntasks=1
#SBATCH --cpus-per-task 4 #haplotype caller can use up to 4, bwa can use more if needed
#SBATCH --mem=8000M #Needs to be 4G abosulte min, realistically should be around 8G+ depending on depths.
#SBATCH --time=120 # in mins: depends on how big your genome is and how many reads you have and how close to the reference it is.
#SBATCH --array=1-??%100 # !! replace the ?? with the total number of samples you have (number of lines in your configfile). if you have less than 100 samples, remove the "%100"

# this is run after sraSetUp.sh
# ASSUMES you used sraSetUp.sh or have all your raw fastq files in a directory ./Raw_Fastqs

#config file for accessions
#should be a list of unique parts of file names for each sample - one per line
config=~/PATH/TO/configfile.txt
# if your file is names something other than configfile.txt, then use your filename.

# get the accession from the list
ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $config)

#ref should be bwa index, samtools index, and gatk dict (have run housekeeping.sh)
REF=~/PATH/TO/REF #### <<<---- put path to ref here, should be to the fasta file (.fasta or .fa), not just the folder

## Variables ##
ploidy=1
qual=30
len=30

#---------------------------
#     Checks
#---------------------------
if [[ ! -e "${REF}" ]]; then
        echo "Reference file: ${REF} cannot be found, Please provide path to reference fasta"
        exit 1;
fi
if [[ -z "${ACC}" ]]; then
        echo "Accession: ${ACC} is blank, please try again."
        exit 1;
fi

#===========================================================================
#                            QC and Trim
#===========================================================================
# ASSUMES you used sraSetUp.sh or have all your raw fastqfiles in a directory ./Raw_Fastqs

### Find R1 and R2 -----
# find the newly created files since they could have different ways of denoting R1/R2
cd Raw_Fastqs

fileArray=("${ACC}"*)
    # echo "${fileArray[@]}"
    # Identifying the files since they can have different endings when dumped
if  printf '%s\n' "${fileArray[@]}" | grep -E -i -q  "R1\.f*|_1\.f*|_R1_0.*|_1"; then
        R1=$(printf '%s\n' "${fileArray[@]}" | grep -E -i 'R1\.f*|_1\.f*|_R1_0.*|_1')
elif [[ -e "${ACC}.fastq.gz" ]]; then #for a merged file, it gets treated as R1
        R1="${ACC}.fastq.gz"
else
        R1="NA"
fi

# for R2
if printf '%s\n' "${fileArray[@]}" | grep -E -i -q "R2\.f*|_2\.f*|_R2_0.*|_2$"; then
        R2=$(printf '%s\n' "${fileArray[@]}" | grep -E -i 'R2\.f*|_2\.f*|_R2_0.*|_2$')
else
        R2="NA"     
fi

unset fileArray
cd .. || exit

###------

### Fastp QC ------

# load fastp module for trimming and filtering reads
module load fastp

mkdir -p Trimmed
mkdir -p Fastp_Logs # will only make it if not already made (so needed for the first one)

if [ "$R2" == "NA" ]; then # If not a paired sample...

        fastp -i Raw_Fastqs/"${R1}" \
                --out1 "Trimmed/${ACC}_R1_trimmed.fastq.gz" \
                --low_complexity_filter \
                -q ${qual} --cut_right --cut_front \
                --length_required ${len} \
                --html Fastp_Logs/${ACC}.html 
else  # is a paired sample
		
        fastp -i Raw_Fastqs/"${R1}" \
                -I Raw_Fastqs/"${R2}" \
		--out1 Trimmed/"${ACC}"_R1_trimmed.fastq.gz \
		--out2 Trimmed/"${ACC}"_R2_trimmed.fastq.gz \
                --detect_adapter_for_pe --low_complexity_filter \
                --cut_right --cut_front -q ${qual} \
                --length_required ${len}} \
                --html Fastp_Logs/${ACC}.html 
fi


echo "QC Finished!"

#---------------------------------------------------------------------------
#                            Map & De-Dupe
#---------------------------------------------------------------------------

##### Mapping ######

mkdir -p MappedReads
R1=Trimmed/${ACC}_R1_trimmed.fastq.gz
R2=Trimmed/${ACC}_R2_trimmed.fastq.gz


module load picard
module load gatk # make sure you have accepted the license agreement for gatk, otherwise it will not run
module load samtools
module load bwa

javamem=$((SLURM_MEM_PER_NODE-2000)) #need to make sure there will be enough memory -
                                     #SLURM_MEM_PER_NODE reports in Mb so equivelent to total memory allocated less 2Gb to make sure enough extra space for Java. 
# TODO add check to make sure there is at least 2Gb of memory total
export JAVA_TOOL_OPTIONS="-Xmx${javamem}m"


if [[ ! -e "${R1}" && ! -e "${R2}" ]]; then  
        echo "Reads file ${R1} and ${R2}\tno reads files found - manually check it out ($(date +'%d/%m/%y %H+3:%M:%S'))"
        exit 1;
fi


if [[ ! -e "${R2}" ]]; then # If it is not paired reads
        
        #Need to add read groups during mapping with BWA (-R) or gatk complains
        #downlstream (we assume the sample is not multi-lane). 
        #samtools options in order: bam, w/ headers, exclude unmapped, include
        #only greater length than $len (30 default), Skip alignments with MAPQ
        #smaller than $qual (default 30), send unmapped to null since we don't
        #need those reads. 
        bwa mem "${REF}" "${R1}" -t ${SLURM_CPUS_PER_TASK} \
                -R "@RG\tID:${ACC}\tSM:${ACC}" |\
                samtools view -b -h -F 4 -m ${len} -q ${qual} -U /dev/null |\
                samtools sort -o "MappedReads/${ACC}_sorted.bam" -

        # Mark PCR duplicates       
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

# make sure the bam file was created and remove intermediate file, if not exit
# the script to make debugging easier
if [[ ! -e "MappedReads/${ACC}_sorted-md.bam" ]]; then
        echo "Something went wrong while mapping or de-duping, check it out ($(date +'%d/%m/%y %H+3:%M:%S'))"
        exit 1
else
        rm "MappedReads/${ACC}_sorted.bam" # remove the intermediate bam file to save space
fi

### index the bam file so that gatk can use it for variant calling ###
samtools index "MappedReads/${ACC}_sorted-md.bam"

echo "Done Mapping / indexing"

##### Mapping Statistics ######

# add a header to the combined coverage file only if it doesn't exist yet
( set -o noclobber; printf "#Accession\tchromosome\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n" > combined_full_coverages.txt )

# finds the coverage for each chromosome and outputs to a combined coverage file with the accession name in the first column
samtools coverage -H "MappedReads/${ACC}_sorted-md.bam" |\
        awk -v s=${ACC} '{print s "\t" $0}' >> combined_full_coverages.txt

## second quality checkpoint - if the read depth is too low there is no point in continuing 
# adding the +0.5 makes it round bc it will trunicate the number to int so rounds
# genomeReadDepth=$(samtools depth -a "MappedReads/${ACC}_sorted-md.bam" | awk '{sum+=$3} END {print int((sum/NR)+0.5)}')

# echo "Average sequence depth for ${ACC} is ${genomeReadDepth} ($(date +"%Y-%m-%d %T"))" |\
#         tee -a gvcfs_depts.info

#---------------------------------------------------------------------------
#                            Initial GVCF
#---------------------------------------------------------------------------

# NOTE: 
# You can use the scatter/gather parallel option with SortVCF in the
# gvcf_parallel.sh script instead if you have a large genome. for mitochondrial
# genomes however, its not necessary since they are so small. 

# To do so: delete the lines below and run gvcf_parallel.sh after you finish
# running this script.

###### Varient Calling ########
mkdir -p GVCFs

# assumes gatk is in bin, if its not, manually set path here. !!!
gatk --java-options "-Xmx${javamem}m" HaplotypeCaller \
        -ERC GVCF \
        -L chroms.list \
        -ploidy ${ploidy} \
        -R ${REF} \
        -I MappedReads/${ACC}_sorted-md.bam \
        -O GVCFs/${ACC}.g.vcf.gz 

if [[ -e GVCFs/${ACC}.g.vcf.gz ]]; then
        printf "${ACC}\tGVCFs/${ACC}.g.vcf.gz\n" | tee -a samples.map #needs to be printf for the \t to work
else
        echo "Something went wrong while making the GVCF - Check it out!"
        exit 1
fi
