# This is the command that can be used to call misorients from the sunflower libraries using InvertypeR
# More details at https://github.com/vincent-hanlon/InvertypeR
# Note that because this sunflower is highly homozygous and there should not be SNVs, we're pretending it's haploid so that InvertypeR doesn't try to create an SNV-phased composite file
# Good Strand-seq-quality libraries only!

library(invertyper)

# add more chromosomes if desired
chr <- c('Ha412HOv3Chr01', 'Ha412HOv3Chr02', 'Ha412HOv3Chr03', 'Ha412HOv3Chr16')

i <- invertyper_pipeline(regions_to_genotype=NULL, hard_mask=NULL, soft_mask=NULL,
    chromosomes=chr, haploid_chromosomes=chr, vcf=NULL, numCPU=24, adjust_method='all', 
    save_composite_files=T, write_browser_files=T, discover_breakpointr_inversions=T,
    input_folder="./")
