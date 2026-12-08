	
# A custom script for plotting Strand-seq reads aligned to two chosen chromosomes side-by-side
# Useful for examining an unplaced contig against a main chromosome, because it scales the chromosomes to equal length 
# Same sort of routine as BreakpointR, but again, 
# optimized for two chromosomes of unequal size for manual inspection. Run like this:
# First, source this file in R, and then
# two_chr_bpr_plot(input_dir, chrom1, chrom2, outfile='all_bams_stacked.pdf')



library(Rsamtools)
library(GenomicAlignments)
library(GenomicRanges)

bam_chromosome_bins_stranded <- function(bam_file, chromosome, nbins = 100) {
  # Get chromosome lengths
  if(!(file.exists(gsub(".bam$", ".bam.bai", bam_file)))){
  bam_idx <- indexBam(bam_file)
	}
  bam_header <- scanBamHeader(bam_file)[[1]]$targets
  
  if (!(chromosome %in% names(bam_header))) {
    stop(paste("Chromosome", chromosome, "not found in BAM file"))
  }
  
  chrom_length <- bam_header[chromosome]
  
  # Define bins
  bins <- tileGenome(seqlengths = chrom_length,
                     tilewidth = ceiling(chrom_length / nbins),
                     cut.last.tile.in.chrom = TRUE)
  seqlevels(bins) <- chromosome  # keep only chosen chromosome
  
  # Restrict to chromosome + only first read of pair
  param <- ScanBamParam(
    which = GRanges(chromosome, IRanges(1, chrom_length)),
    flag = scanBamFlag(isFirstMateRead = TRUE)
  )
  
  aln <- readGAlignments(bam_file, param = param)
  
  # Split into forward and reverse reads
  forward_aln <- aln[strand(aln) == "+"]
  reverse_aln <- aln[strand(aln) == "-"]
  
  # Count overlaps
  forward_counts <- countOverlaps(bins, forward_aln)
  reverse_counts <- countOverlaps(bins, reverse_aln)
  
  # Return data.frame
  result <- data.frame(
    bin = seq_along(bins),
    start = start(bins),
    end = end(bins),
    forward_count = forward_counts,
    reverse_count = reverse_counts
  )
  
  return(result)
}

# Example:
# bam_chromosome_bins_stranded("example.bam", "chr1", nbins = 100)

plot_stranded_bins <- function(
  bam_file,
  chromosome,
  nbins = 100,
  outfile = NULL,
  n_ticks = 4,
  device_width_cm = 12,
  device_height_cm = 6,
  panel_width_cm = 6,     # width of plot region
  panel_height_cm = 2,    # total height (2 cm = 1 up + 1 down)
  bottom_margin_cm = 1.8, # room for x labels
  left_margin_cm = 0.5,
  top_margin_cm = 1.2,    # room for title
  right_margin_cm = 0.2
) {
  # Get binned data for this chromosome
  bin_data <- bam_chromosome_bins_stranded(bam_file, chromosome, nbins = nbins)

  # Scale both strands symmetrically
  max_val <- max(c(bin_data$forward_count, bin_data$reverse_count), na.rm = TRUE)
  forward_scaled <- if (max_val > 0) bin_data$forward_count / max_val else bin_data$forward_count
  reverse_scaled <- if (max_val > 0) -bin_data$reverse_count / max_val else -bin_data$reverse_count

  # Open PDF if requested
  if (!is.null(outfile)) {
    pdf(outfile,
        width  = device_width_cm  / 2.54,
        height = device_height_cm / 2.54)
    on.exit(dev.off(), add = TRUE)
  }

  # Convert cm → inches
  cm2in <- function(x) x / 2.54
  mai_in <- c(bottom_margin_cm, left_margin_cm, top_margin_cm, right_margin_cm) |> cm2in()
  pin_in <- c(panel_width_cm, panel_height_cm) |> cm2in()

  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)

  # Shrink spacing between ticks and labels
  par(
    mai  = mai_in,
    pin  = pin_in,
    xaxs = "i",
    yaxs = "i",
    mgp  = c(2, 0.2, 0)   # tick labels closer to axis
  )

  # Empty plot canvas
  mids <- barplot(
    forward_scaled,  # dummy values just to get x positions
    space = 0,
    border = NA,
    col = NA,
    axes = FALSE,
    axisnames = FALSE,
    ylim = c(-1, 1)
  )

  # Forward reads (above axis, orange1)
  rect(
    xleft   = mids - 0.5,
    xright  = mids + 0.5,
    ybottom = 0,
    ytop    = forward_scaled,
    col     = "orange1",
    border  = NA
  )

  # Reverse reads (below axis, dark teal)
  rect(
    xleft   = mids - 0.5,
    xright  = mids + 0.5,
    ybottom = 0,
    ytop    = reverse_scaled,
    col     = "darkslategray4",
    border  = NA
  )

  # Draw baseline at y=0
  abline(h = 0, lwd = 0.8)

  # X-axis ticks in Mb
  tick_idx <- unique(round(seq(1, length(mids), length.out = n_ticks)))
  tick_pos <- mids[tick_idx]
  tick_labels <- sprintf("%.1f", bin_data$start[tick_idx] / 1e6)
  axis(1, at = tick_pos, labels = tick_labels, cex.axis = 0.7, tck = -0.02)
  mtext(paste(chromosome, " position (Mb)"), side = 1, line = 1.0, cex = 0.7)

}

plot_two_chromosomes <- function(
  bam_file,
  chrom1,
  chrom2,
  nbins = 100,
  outfile = NULL,
  panel_width_cm = 6,
  panel_height_cm = 2,
  gap_cm = 2,
  outer_margin_cm = 0.5,  # outer left/right margin
  bottom_margin_cm = 1.8,
  top_margin_cm = 1.5
) {
  # Load binned data once
  bins1 <- bam_chromosome_bins_stranded(bam_file, chrom1, nbins)
  bins2 <- bam_chromosome_bins_stranded(bam_file, chrom2, nbins)

  b1sum<-sum(bins1$forward_count) + sum(bins1$reverse_count)
  b2sum<-sum(bins2$forward_count) + sum(bins2$reverse_count)

  if(!(b1sum>4 && b2sum>4)){
    return(NULL)
  }else{

  # Total width and height of device
  total_width_cm <- panel_width_cm*2 + gap_cm + outer_margin_cm*2
  total_height_cm <- panel_height_cm + top_margin_cm + bottom_margin_cm

  # Open PDF if requested
  if (!is.null(outfile)) {
    pdf(outfile,
        width  = total_width_cm / 2.54,
        height = total_height_cm / 2.54)
    on.exit(dev.off(), add = TRUE)
  }

  cm2in <- function(x) x / 2.54
  par(oma = c(0,0,0,0), mar = c(bottom_margin_cm,0.5,0.5,0.5), xaxs = "i", yaxs = "i")

  # Coordinates for first panel
  left1 <- outer_margin_cm / total_width_cm
  right1 <- (outer_margin_cm + panel_width_cm) / total_width_cm

  # Coordinates for second panel
  left2 <- (outer_margin_cm + panel_width_cm + gap_cm) / total_width_cm
  right2 <- (outer_margin_cm + 2*panel_width_cm + gap_cm) / total_width_cm

  # Font size for text
  cex_text <- 0.7

  # Plot first chromosome
  par(fig = c(left1, right1, 0, 1), new = FALSE)
  plot_stranded_bins(
    bam_file = bam_file,
    chromosome = chrom1,
    nbins = nbins,
    outfile = NULL,
    panel_width_cm = panel_width_cm,
    panel_height_cm = panel_height_cm,
    bottom_margin_cm = bottom_margin_cm,
    left_margin_cm = 0.5,
    top_margin_cm = 0.2,
    right_margin_cm = 0.2
  )

  # Plot second chromosome
  par(fig = c(left2, right2, 0, 1), new = TRUE)
  plot_stranded_bins(
    bam_file = bam_file,
    chromosome = chrom2,
    nbins = nbins,
    outfile = NULL,
    panel_width_cm = panel_width_cm,
    panel_height_cm = panel_height_cm,
    bottom_margin_cm = bottom_margin_cm,
    left_margin_cm = 0.5,
    top_margin_cm = 0.2,
    right_margin_cm = 0.2
  )
  # Chromosome name above second panel
  par(fig = c(0,1,0,1), new = TRUE)

  text(x=0.5,y=0.8,labels=c(bam_file), cex=cex_text)
}}
two_chr_bpr_plot <- function(
  input_dir,
  chrom1,
  chrom2,
  nbins = 100,
  outfile = "all_bams_stacked.pdf",
  panel_width_cm = 6,
  panel_height_cm = 2,
  gap_between_chroms_cm = 2,
  gap_between_rows_cm = 1,
  outer_margin_cm = 0.5,
  top_margin_cm = 1.5,
  bottom_margin_cm = 1.8
) {

  bam_files <- list.files(input_dir, pattern = "\\.bam$", full.names = TRUE)
  if (length(bam_files) == 0) stop("No BAM files found in input directory")
  n_rows <- length(bam_files)


	pdf(outfile, width=7, height=1.8)

# Set layout: n rows, 1 column
par(mfrow=c(n_rows, 1), mar=c(0,0,0,0))

# Loop over plots
for (i in 1:n_rows) {

plot_two_chromosomes(
  bam_files[[i]],
  chrom1=chrom1,
  chrom2=chrom2,
  nbins = nbins,
  outfile = NULL,
  panel_width_cm = 6,
  panel_height_cm = 2,
  gap_cm = 2,
  outer_margin_cm = 0.5,  # outer left/right margin
  bottom_margin_cm = 0,
  top_margin_cm = 0)
 

}

# Close PDF device
dev.off()
}
