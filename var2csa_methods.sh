# Pre (Nina): Methods for creating the initial multiallelic VCF: P.F.Master

# 1. Set genotypes:

bcftools view Pf_dataset_Oct24_var2csa_filt_multi.samples.vcf.gz | /mnt/storage11/sophie/fastq2matrix/scripts/setGT.py --fraction 0.8 | bcftools view -O z -c 1 -o Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.vcf.gz

# 2. Normalise/select biallelic, remove heavy missingness:

# Normalizes a VCF by splitting multiallelic variants into separate records and writes a compressed VCF
bcftools norm -m -any Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.vcf.gz -Oz -o Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.vcf.gz
# Lines   total/split/realigned/skipped:  2455/1147/0/0

# Filter out samples with heavy missingness (more than 20% missing genotypes)
bcftools filter -e 'F_MISSING > 0.2' Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.vcf.gz -O z -o Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.vcf.gz
# 3117 SNPs
# 17562 different samples

# 3. Do PCA
# Create distance matrix
plink --vcf Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.vcf.gz --distance square --double-id --out Pf_var2csa --threads 6 --allow-extra-chr
/mnt/storage11/sophie/gitrepos/var2csa/Create_PCA.R

# 4. Remove polyclonal samples

bcftools view -S ^polyclonalsamples.txt Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.vcf.gz -Oz -o Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.polyclonalremoved.vcf.gz
# There are now 11165 samples remaining

# Mask heterozygous alleles (make mixed into ./.)
# view heterozygous sites
bcftools view -g het -H Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.polyclonalremoved.vcf.gz
# set heterozygous sites to missing (we are now dealing with polyclonal samples only so there shouldn't be any)
bcftools filter -S . -e 'GT="het"' Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.polyclonalremoved.vcf.gz -Oz -o Pf_dataset_Oct24_var2csa_filt_multi.samples.GT.norm.fmiss20.polyclonalremoved.hetasmissing.vcf.gz

# 5. Reconstruct pf var2csa sequences from cram files

# Check the depth of coverage for the var2csa sequence within the cram files
# moving over in batches from Nina folder

# Batch one scp ERR2899*
# Batch two scp ERR2891*
# Batch three scp ERR2892*
# Batch four scp ERR2893* ERR2894*

scp nbillows@10.18.0.16:/mnt/storage13/nbillows/Pf_09_24/Pfalciparum_09_24_v2/cram/'ERR2894*' .

# Define the BED file containing the regions
regions_bed="/mnt/storage11/sophie/var2csa/cram/var2csa.bed"
ref_fasta="/mnt/storage11/sophie/reference_genomes/pfal_3D7_ref_genome/Pfalciparum.genome.fasta"

# Read each BAM file from bamlist.txt and run mosdepth
while read cramfile; do
    # Extract the sample name from the BAM file path (assuming it's the file name without the extension)
    sample_name=$(basename "$cramfile" .cram)
    
    # Run mosdepth for the current sample
    mosdepth \
    --fasta "$ref_fasta" \
    --by "$regions_bed" \
    "cram_coverage_output_batch4/${sample_name}" \
    "$cramfile"
done < cramfiles_batch4.txt

# view the coverage 
zcat *.regions.bed.gz | less


