#!/bin/bash
#This program takes fastq data from pool-seq, extracts alleles frquencies, filters for biallelic polymorphisms, performs QC filtering, and converts it into population-wise .pool fies - the format required for ReLERNN 
#an adapted version of save_Polymorphic_sites_Serotonin_pops.sh (from François)

# PATH OF THE RAW DATA
RefGenome_Path="/kingdoms/gev/workspace9/nbaskara/pool_seq_data/reference/20220216_c_elegans_WS283.genome.fa"
ID_PATH1="/kingdoms/gev/workspace8/sequenced_data_3/TOM_PAREE/rawd_R_hom/all"
ID_PATH2="/kingdoms/gev/workspace8/sequenced_data_3/TOM_PAREE/rawd_R_hom/all2"

#### For each population - alignment and filtering of fastq files
populations=$(grep -v "#" "/kingdoms/gev/workspace9/nbaskara/pool_seq_data/populations.txt")
#populations.txt is a list of population names without any other filename extensions, etc. it needs to have a match to the filename of the .fastq file

for L in $populations
do
    echo "Starting $L"

    mapfile -t hits < <(grep "$L" "/kingdoms/gev/workspace8/sequenced_data_3/TOM_PAREE/rawd_R_hom/listoffiles.txt" | head -n 2)
    #listoffiles is the list of all input fastq filenames relative to the main directory - this line will have to be edited depending on how the data is stored. Here it is written to search for the file location of the forward and reverse fastq of each population in the populations.txt file within the files listed in listoffiles (choses the first and second hit).
    forward=$(basename "${hits[0]}")
    reverse=$(basename "${hits[1]}")

    #this part is only required since my data was stored in 2 different folders
    if [[ -f ${ID_PATH1}/"$forward" ]]; then
        cd "${ID_PATH1}"
    elif [[ -f "${ID_PATH2}/$forward" ]]; then
        cd "${ID_PATH2}"
    else
        continue
    fi

    
    fastp \
        -i $forward \
        -I $reverse \
        -o /kingdoms/gev/workspace9/nbaskara/pool_seq_data/fastq_filtered/${L}.F.trimmed.fastq.gz \
        -O /kingdoms/gev/workspace9/nbaskara/pool_seq_data/fastq_filtered/${L}.R.trimmed.fastq.gz \
        -h /kingdoms/gev/workspace9/nbaskara/pool_seq_data/fastq_filtered/fastp_reports/${L}.html \
        -j /kingdoms/gev/workspace9/nbaskara/pool_seq_data/fastq_filtered/fastp_reports/${L}.json \
        --thread 4
        #4 is the maximum thread number fastp will use

    echo "$L fastp done."

    cd /kingdoms/gev/workspace9/nbaskara/pool_seq_data

    # Align the fastq 
    bwa mem -t 16 ${RefGenome_Path} fastq_filtered/${L}.F.trimmed.fastq.gz fastq_filtered/${L}.R.trimmed.fastq.gz -o mapped_bam/${L}.sam
    echo "$L alignment done."

    ## Sort and filter, remove duplicates
    #Convert sam output into bam format, remove sam files
    samtools-1.23.1 view -@ 7 -b mapped_bam/${L}.sam > mapped_bam/${L}.bam
    rm mapped_bam/${L}.sam

    # Preliminary step to be able to mark duplicates: pair information between paired reads, add mate score tags, sort by position
    samtools-1.23.1 fixmate -@ 7 -rm mapped_bam/${L}.bam mapped_bam/${L}_fixmate.bam
    samtools-1.23.1 sort -@ 7 mapped_bam/${L}_fixmate.bam >  mapped_bam/${L}_sorted.bam

    # Remove duplicates
    samtools-1.23.1 markdup -@ 7 -r mapped_bam/${L}_sorted.bam mapped_bam/${L}_sorted_noDup.bam
    echo "$L duplicates removed."
    # # Remove tmp files (there should be more to remove)
    rm mapped_bam/${L}.bam
    rm mapped_bam/${L}_fixmate.bam
    rm mapped_bam/${L}_sorted.bam

    # Index the files 
    samtools-1.23.1 index -@ 7 mapped_bam/${L}_sorted_noDup.bam

    # Filter for uniquely mapped reads
    samtools-1.23.1 view -@ 7 -q 20 -f 0x0002 -F 0x0004 -F 0x0008 -b mapped_bam/${L}_sorted_noDup.bam > filtered_bam/${L}_filtered.bam
    rm mapped_bam/${L}_sorted_noDup.bam
    echo "$L mapping done."
done

# create the sync file from the list of bam files
all_bam_to_sync=$(ls filtered_bam/*G41_filtered.bam) # List of bam files all in a single directory

ls filtered_bam/*G41_filtered.bam > all_bam_list.txt

CHROMOSOMES=("I" "II" "III" "IV" "V" "X")

#we split it by chromosome to avoid memory issues, and make it easier to load the files into R
for CHR in "${CHROMOSOMES[@]}"
do
    echo "Processing Chromosome: $CHR"
    
    # Generate mpileup and sync for this chromosome
    mpileup2sync-jar \
        --input <(samtools-1.23.1 mpileup -r "$CHR" -B -Q 0 -f $RefGenome_Path $(cat all_bam_list.txt)) \
        --output rec1_exp_CHR${CHR}.sync \
        --fastq-type sanger \
        --min-qual 20 \
        --threads 16
    echo "${CHR} syncing done."

    # process with R script immediately
    Rscript save_Polymorphic_sites.R all_bam_list.txt "rec1_exp_CHR${CHR}.sync" "CHR${CHR}"
    echo "${CHR} filtered for polymorphisms, and extracted frequencies."

    # clean up intermediate files to save disk space
    rm "${CHR}.sync"
done

# Concatenate filtered .pool files with poly sites
for L in $populations
do
    cat ${L}*_CHRI_poly.pool ${L}*_CHRII_poly.pool ${L}*_CHRIII_poly.pool ${L}*_CHRIV_poly.pool ${L}*_CHRV_poly.pool ${L}*_CHRX_poly.pool  > filtered_pool/${L}.pool
    rm  ${L}*_CH*_poly.pool
    rm rec1_exp_CHR*.sync
    echo "$L poolfile generated."
done
