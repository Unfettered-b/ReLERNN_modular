# 2026_Nivedha_biosantexc_internship: ReLERNN Pipeline
Deep learning to estimate recombination rates using ReLERNN


worked on from 11/05/26 to 28/07/26 by Nivedha Baskaran
A run is currently being executed in workspace7 (as of 27/07/2026), I have been primarily working in workspace9.
The codes in this repository can be found at /kingdoms/gev/workspace9/nbaskara/ReLERNN_pipeline/ as well, with some changes

## 1. Select Pool-seq data:
   - The pipeline starts from a fastq input - assuming paired-end sequencing was done
   - I have used the raw files from "/kingdoms/gev/workspace8/sequenced_data_3/TOM_PAREE/rawd_R_hom/"
   - all information about this data is available in the source directory

## 2. Convert this into .pool file (ReLERNN's expected input: my example can be found at /kingdoms/gev/workspace9/nbaskara/ReLERNN/gen41.pool)
   - submit the FastqToPool.sub submission file, it runs the executable fastq_to_pool.sh
   - this segment of the pipleine is meant to take fastq from poolseq and uses:
     - fastp for read trimming and QC filtering
     - bwa for aligning the reads to the reference (20220216_c_elegans_WS283.gemnome.fa)
     - samtools to do sam->bam coversion, remove duplicates, index the files, and filter for uniquely mapped reads
   - removes unimportant temporary files as it goes (can even edit the code to remove more files if needed)
   - then uses mpileup2sync to extract chromosome-wise allele counts as a single sync file for all populations
   - then loads the chromosome-wise syncfile into an R-script (save_Polymorphic_sites.R)
     - filters the snps for biallelic polymorphisms and other QC filters (coverage in [15,200], at least 10 alt reads, not fixed (freq 0 or 1) in THIS population, and not NA)
     - outputs the required .pool format which contains the chomosomal position and frequency of each polymorphism
   - my resulting .pool files are stored at "/kingdoms/gev/workspace9/nbaskara/pool_seq_data/filtered_pool" - only generation 41 of each population

## 3. Run ReLERNN (Github Page: https://github.com/kr-colab/ReLERNN, Manuscript: https://doi.org/10.1093/molbev/msaa038)
   - run the Pileline.sub submission file - it runs pipeline.sh, which is based on the example in the github documentation
   - single .pool file as input - can combine many samples as long as chromosome name is distinct, as it splis the input by chromosome anyway
   - 4 steps available - first 3 must all be run for every input
     - i. ReLERNN_SIMULATE_POOL:
       - currently written to simulate the recomended number of training, test and avalidation datasets
       - also calulates parameters from input data to simulate reaslistic genomes and for other downstream processes
     - ii. ReLERNN_TRAIN_POOL:
       - trains the model on the simulated data, which was generated with uniform recombination rate in each individual genome. each genome has a different rate
       - needs to be run each time, cannot recycle a trained model from a previous run as it uses matrices calculated in the previous step based on input data
       - this takes the longest amount of time
       - number of epochs is set to 1000 (default). the model will train until it doesnt see any improvement in it model and automatically move to the next step, so usually doesn't need 1000 epochs, stops at around 350-400
     - iii. ReLERNN_PREDICT_POOL:
       - gives per base recombination rate over non-overlapping windows in the input chromosomes
       - the size of this window is determined according to the snp density - window with 1750 SNPs on average, calculated in first step itself. might be different for wach chromosome
     - iv. ReLERNN_BSCORRCT:
       - not required, does bootstrapping to calculate the model's confidence in its predictions
       - can avreage over multiple replicates instead
  - Final Output: .txt file with per base recombination rate over non-overlapping windows
     
## 4. Plot the recombination landscape:
   - plot.py
   - still need to work on this, as i havent yet gotten output from ReLERNN after the last discussion with Henrique
   - plot average over multiple replicates with standard deviation for each chromosome, and compare rec1 mutant vs WT - NGM and salt
   - Input column 1 format: popname.chromosome: e.g. HR1G41.I, LR2G41.V, SHR3G41.X, SLR1G41.II
   - usage: python plot.py <input_file.txt>

If I am unable to access my IBENS email, please contact me at nivedha22@iisertvm.ac.in.
