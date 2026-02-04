# var2csa
VAR2CSA Analysis

1. Set genotypes- bcftools view %(prefix)s..vqslod.filt.snps.vcf.gz | setGT.py --fraction %(mix)s | bcftools view -O z -c 1 -o %(prefix)s.GT.vqslod.filt.snps.vcf.gz"
2. Normalise/ select biallelic, remove heavy missingness. 
3. Do PCA...
4. Remove polyclonal (get list from Nina) and ensure masking of heterozygous alleles (make mixed ./.)
5. Use all snps to reconstruct pf var2csa sequences
6. Analysis using dnaSNP
Additional analyses: potentially Fst find fixed snps in populations etc
