# example setup of breakpointr for visually examining strand-seq libraries aligned to some genome assembly
# the input folder must contain single-cell BAM files



library(breakpointR)

pdf()

breakpointr(inputfolder="./", outputfolder="./BPR_output", pairedEndReads=TRUE, numCPU=12,windowsize=175,binMethod="reads",
        background=0.15, chromosomes=c('Ha412HOv3Chr01', 'Ha412HOv3Chr02', 'Ha412HOv3Chr03', 'Ha412HOv3Chr04'), maskRegions=NULL)

dev.off()
