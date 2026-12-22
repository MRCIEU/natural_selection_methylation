#!/bin/bash

module load apps/plink2/2.00a68LM
module load apps/plink1.9/1.90-b77
related="yes"
plink2="plink2"
plink="plink"
nthreads="16"
# SNP quality control thresholds
snp_hwe="1e-6"      # Hardy-Weinberg equilibrium p-value threshold
snp_maf="0.01"      # Minor allele frequency minimum
snp_miss="0.05"     # Maximum SNP missingness rate
snp_imiss="0.05"    # Maximum individual missingness rate

# Genetic relatedness matrix (GRM) parameters
rel_cutoff="0.05"       # Relatedness coefficient threshold for sample exclusion
grm_maf_cutoff="0.01"   # MAF threshold for SNPs used in GRM calculation

bfile_raw="LCT_HLA"
bfile="data"
intersect_ids_plink="ids.txt"
hm3_snps="hapmap3_autosome_withoutlong-range.LDSNPs.recode.snplist.gz"
grmfile_all="data"
pca="pca"
n_pcs=20
genetic_outlier_ids="genetic_outliers.txt"
pca_sd="7"
pcs_all="${pca}.eigenvec"
pcaplot="../results/pcaplot.pdf"

echo "As 1000G reference panel used, filtering to just SNP variants"
# create list of snps
    awk '{
        if (length($5) == 1 && length($6) == 1) {  # Check if columns 5 and 6 have single characters
            if ($5 ~ /^[ATCG]/ && $6 ~ /^[ATCG]$/) {  # Check if both columns contain A, T, C, or G (removed unnecessary $ from end of regex)
                print $2;
            } 
        }
    }' "${bfile_raw}.bim" > "${bfile}.snps.keep"

# qc and format input genetic data
echo "Formatting input genetic data"
# ${intersect_ids_plink} is from 01a, it contains the IDs of samples that intersect with the genetic and methylation data

${plink2} \
    --bfile ${bfile_raw} \
    --extract ${bfile}.snps.keep \
    --keep ${intersect_ids_plink} \
    --maf ${snp_maf} \
    --hwe ${snp_hwe} \
    --geno ${snp_miss} \
    --mind ${snp_imiss} \
    --make-bed \
    --out ${bfile} \
    --allow-extra-chr \
    --human \
    --output-chr 26 \
    --chr 1-23 \
    --threads ${nthreads}

cp ${bfile}.bim ${bfile}.bim.original

# format SNP ids to chr:position_A1_A2 (ascii sorted order)
echo "Formatting SNP IDs to chr:pos_A1_A2"
${plink2} \
	--bfile ${bfile} \
	--set-all-var-ids @:#_\$1_\$2 \
	--make-bed \
	--out ${bfile}1 \
	--output-chr 26 \
    --threads ${nthreads}

#Recode alleles to uniform format eg. remove SNPs with alternate coding
cp ${bfile}.bim ${bfile}.bim.original1
mv ${bfile}1.bed ${bfile}.bed
mv ${bfile}1.bim ${bfile}.bim
mv ${bfile}1.fam ${bfile}.fam


${plink2} \
	--bfile ${bfile} \
	--rm-dup exclude-mismatch \
	--make-bed \
	--output-chr 26 \
	--out ${bfile}1 \
	--threads ${nthreads}

cp ${bfile}.bim ${bfile}.bim.original2
mv ${bfile}1.bed ${bfile}.bed
mv ${bfile}1.bim ${bfile}.bim
mv ${bfile}1.fam ${bfile}.fam

#From GoDMC
echo "Creating kinship matrix (GCTA)"
gunzip -c ${hm3_snps} > temp_hm3snps.txt
${plink2} \
    --bfile ${bfile} \
    --extract ../data/temp_hm3snps.txt \
    --maf ${grm_maf_cutoff} \
    --make-grm-bin \
    --out ${grmfile_all} \
    --threads ${nthreads} \
    --autosome

#From GoDMC
${R_directory}Rscript ../scripts/grm_relateds.R \
   ${grmfile_all} \
   ${grmfile_relateds} \
   ${rel_cutoff}

#Calculate PCs

#From GoDMC
${plink2} \
    --bfile ${bfile} \
    --extract ../data/temp_hm3snps.txt \
    --indep-pairwise 10000 5 0.1 \
    --maf 0.2 \
    --out ${pca} \
    --autosome \
    --threads ${nthreads}

${plink2} \
        --bfile ${bfile} \
        --extract ${pca}.prune.in \
        --make-bed \
        --out ${bfile}_ldpruned \
        --threads ${nthreads}

#From GoDMC
Rscript ../scripts/pcs_relateds.R \
        ${bfile}_ldpruned \
        ${pca} \
        ${n_pcs} \
        ${nthreads}

#From GoDMC
Rscript ../scripts/genetic_outliers.R \
    ${pcs_all} \
    ${pca_sd} \
    ${n_pcs} \
    ${genetic_outlier_ids} \
    ${pcaplot}
