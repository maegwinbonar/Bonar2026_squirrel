## 3 - Genetic differentiation

#### Fst in ANGSD

Using ANGSD to calculate Fst values using genotype likelihoods for habitat and morph comparison
From:https://www.popgen.dk/angsd/index.php/Fst

```
# Input

# saf files generated in ANGSD (example given for chr1)
# one saf file per populaiton/group comparison (urban, rural, blackurb, grayurb)

1_urban.saf.idx
1_rural.saf.idx
1_blackurb.saf.idx
1_grayurb.saf.idx

```

Use winsfs to calculate 2d sfs for each comparison

```
winsfs --verbose --threads 8 --seed 33 1_urban.saf.idx 1_rural.saf.idx > hab/urban_rural_1.sfs; winsfs view --fold hab/urban_rural_1.sfs | tail -n+2 > hab/urban_rural_1.sfs.folded"

winsfs --verbose --threads 8 --seed 33 1_blackurb.saf.idx /1_grayurb.saf.idx > morph/blackurb_grayurb_1.sfs; winsfs view --fold morph/blackurb_grayurb_1.sfs | tail -n+2 > morph/blackurb_grayurb_1.sfs.folded"
```

Index the sfs files using realSFS
```
module load angsd; realSFS fst index 1_urban.saf.idx 1_rural.saf.idx -sfs hab/urban_rural_1.sfs.folded -whichFst 1 -P 8 -fold 1 -fstout hab/urban_rural_1

module load angsd; realSFS fst index 1_blackurb.saf.idx 1_grayurb.saf.idx -sfs morph/blackurb_grayurb_1.sfs.folded -whichFst 1 -P 8 -fold 1 -fstout morph/blackurb_grayurb_1
```

Use realSFS to extract the fst values
```
module load angsd; realSFS fst stats2 hab/urban_rural_1.fst.idx -win 50000 -step 10000 > hab/urban_rural_1.fst.window"

module load angsd; realSFS fst stats2 morph/blackurb_grayurb_1.fst.idx -win 50000 -step 10000 > morph/blackurb_grayurb_1.fst.window"
```

Bring into R to visualize

Load packages and functions
```
#### load required packages ####
library(data.table)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(ggbeeswarm)
library(gtools)
library(adegenet)
library(writexl)
library(ade4)
library(adegenet)
library(parallel)


#### function for manhattan plot ####
# for genome wide plots #
# slightly modified from https://github.com/pcgoddard/Burchardlab_Tutorials/wiki/GGplot2-Manhattan-Plot-Function #
# tajima #
gg.manhattan.fst <- function(df, col, title){
  # format df
  df.tmp <- df %>% 
    
    # Compute chromosome size
    group_by(chr) %>% 
    summarise(chr_len=max(midpos/1000000)) %>% # dividing pos by 2 to prevent integer overflow
    arrange(as.numeric(chr)) %>%
    
    # Calculate cumulative position of each chromosome
    mutate(tot=cumsum(chr_len)-chr_len) %>%
    select(-chr_len) %>%
    
    # Add this info to the initial dataset
    left_join(df, ., by=c("chr"="chr")) %>%
    
    # Add a cumulative position of each SNP
    #arrange(Chr, WinCenter) %>%
    mutate( poscum=midpos/1000000+tot) # dividing pos by 2 to prevent integer overflow
  
  # Add highlight and annotation information
  # mutate( is_highlight=ifelse(SNP %in% highlight, "TRUE", "FALSE")) %>%
  #mutate( is_annotate=ifelse(P < threshold, "yes", "no"))
  
  # get chromosome center positions for x-axis
  axisdf <- df.tmp %>% group_by(chr) %>% summarize(center=( max(poscum) + min(poscum) ) / 2 )
  
  ggplot(df.tmp %>% filter(nsites > 25), aes(x=poscum, y=fst)) +
    # Show all points
    geom_line(color=col, linewidth=0.2) +
    ylim(0,0.5) +
    #scale_color_manual(values = rep(col, 22 )) +
    # Add highlighted points
    #geom_point(data=subset(df.tmp, highlight==TRUE), color="magenta", size=0.5)+
    # custom X axis:
    #scale_x_continuous( label = axisdf$Chr, breaks= axisdf$center ) +
    scale_y_continuous(expand = c(0, 0)) + # expand=c(0,0)removes space between plot area and x axis 
    
    # add axis titles
    ggtitle(paste0(title)) +
    labs(x = "Mb", y = "Fst")
  
  # add BH and bonferroni thresholds
  #geom_hline(yintercept=mean(df.tmp$Tajima))
  #geom_hline(yintercept = bh_threshold) + # BH (fdr)
  #geom_hline(yintercept = bonf_threshold, linetype="dashed") # bonferroni
  
  # Add label using ggrepel to avoid overlapping
  #geom_label_repel(data=df.tmp[df.tmp$is_annotate=="yes",], aes(label=as.factor(SNP), alpha=0.7), size=5, force=1.3) +
  
  # Custom the theme:
  #theme_pubr(legend = 'none')
}
```

Read in the data

```
#### read in data #####
# habitat comparison data #
files_hab <- list.files(path = "mass/hab", 
                        pattern = "urban_rural.*window",
                        full.names = TRUE)
temp_hab <- lapply(files_hab, fread)
data_hab <- rbindlist(temp_hab)
colnames(data_hab) <- c('region','chr','midpos','nsites','fst')

data_hab_chr <- data_hab %>% 
  filter(!str_detect(chr,'^C')) %>%
  arrange(as.numeric(chr))
  
# add comparison column #
data_hab_chr <- data_hab_chr %>% mutate(comp = 'hab')

# change negative fst values to 0 #
data_hab_chr$fst <- ifelse(data_hab_chr$fst < 0, 0, data_hab_chr$fst)

# global hab fst #
hab_fst_global <- data_hab_chr %>% filter(nsites > 99) %>% summarise(mean = mean(fst))
hab_fst_global

# morph comparison data #
files_morph <- list.files(path = "mass/morph",
                          pattern = "blackurb_grayurb.*window",
                          full.names = TRUE)
temp_morph <- lapply(files_morph, fread)
data_morph <- rbindlist(temp_morph)
colnames(data_morph) <- c('region','chr','midpos','nsites','fst')
data_morph_chr <- data_morph %>% 
  filter(!str_detect(chr,'^C')) %>%
  arrange(as.numeric(chr))
  
# add comparison column #
data_morph_chr <- data_morph_chr %>% mutate(comp = 'morph')

# change negative fst values to 0 #
data_morph_chr$fst <- ifelse(data_morph_chr$fst < 0, 0, data_morph_chr$fst)

# global morph fst #
morph_fst_global <- data_morph_chr %>% filter(nsites > 99) %>% summarise(mean = mean(fst))
morph_fst_global
```

Genome-wide Plot
```
###### genome wide plot ----
# calculate 99th percentile of FST values for habitat comparison #
# sites above this threshold may represent true differentiation between black and grey morphs #
hab_percentile_99 <- quantile(data_hab_chr$fst, probs = 0.99)
hab_percentile_99

morph_percentile_99 <- quantile(data_morph_chr$fst, probs = 0.99)
morph_percentile_99

a <- gg.manhattan.fst(data_hab_chr,"#f4b41a",'urban vs. rural') +
  geom_hline(data=data_hab_chr, aes(yintercept=mean(fst)), color='black', size=0.3)+
  geom_hline(data=data_hab_chr, aes(yintercept=hab_percentile_99), linetype='dashed', color='black', size=0.5) +
  ylim(0,0.2)

b <- gg.manhattan.fst(data_morph_chr,'#143d59','melanic vs. gray') +
  geom_hline(data=data_morph_chr, aes(yintercept=mean(fst)), color='black', size=0.3) +
  geom_hline(data=data_morph_chr, aes(yintercept=morph_percentile_99), linetype='dashed', color='black', size=0.5) +
  ylim(0,0.2)

ggarrange(a+rremove('xylab'),#+rremove('x.text')+rremove('x.ticks')
          b+rremove('xylab'),
          ncol = 1, nrow = 2) %>%
  annotate_figure(left=(text_grob(expression(bold('F'[ST])), rot=90)),
                  bottom=text_grob('Mb', face='bold')) %>%
  ggsave(filename=paste('mass_plots/fst_genome',".pdf",sep=""), device='pdf')

```


#### PCAdapt

Input required for PCAdapt is a bedfile of SNPs squirrel_pruned_maf05_chr.bed

Libraries

```
library(tidyverse)
library(here)
library(ggplot2)
library(scales)
library(reticulate)
library(dplyr)
library(ggvenn)
library(extrafont)
library(forcats)
library(ggrepel)
library(rgdal)
library(stats)
library(pcadapt)
library(RColorBrewer)
```

Data

```
# read the file
x <- read.pcadapt("squirrel_pruned_maf05_chr.bed", type = "bed")
```

pcadapt

```
# Run pcadapt with a large number of PCs
pcadapt_res <- pcadapt(x, K = 10)

# Create a scree plot
plot(pcadapt_res, option = "screeplot")
plot(pcadapt_res)

plot(pcadapt_res, option = "scores")
```

Choose PCs
```
# perform the analysis
pcadapt_res <- pcadapt(
  x, 
  method = c("mahalanobis"),
  min.maf = 0.05,
  LD.clumping = NULL,
  tol = 1e-04,
  K = 2) # choose the right K for your data

str(pcadapt_res)
```

Import bim file

```
#   ____________________________________________________________________________
#   import the bim file with the SNP data                                   ####
snps <-
  read_delim(               # to learn about the options use here, run ?read_delim on the console.
    here(
      "squirrel_pruned_maf05_chr.bim"
    ),                           # use library here to load it
    col_names      = FALSE,      # we don't have header in the input file
    show_col_types = FALSE,      # suppress message from read_delim
    col_types      = "ccidcc"    # set the class of each column
  )
#
# set column names
colnames(
  snps
) <-                             # to add a header in our tibble
  c(
    "Scaffold", "SNP", "Cm", "Position", "Allele1", "Allele2"
  )
#
# check the tibble
head(snps)

# make snp id
snps$SNP <- paste(snps$Scaffold, snps$Position, sep = "_")
```

Combine into a data frame

```
# Combine into a data frame
pcadapt_res_df <- data.frame(
  SNP = snps$SNP,
  Chromosome = snps$Scaffold,
  Position = snps$Position,
  pvalues = pcadapt_res$pvalues,
  stat = pcadapt_res$stat
) |> drop_na()
head(pcadapt_res_df)
```

Adjust

```
# Adjust the p-values using Benjamini-Hochberg method
padj <- p.adjust(pcadapt_res_df$pvalues,method="BH")

# Define significance level
alpha <- 0.05

# Get indices of significant SNPs
outliers_indices <- which(padj < alpha)
head(outliers_indices)
# Get the SNP IDs of the outliers
outlier_snps <- pcadapt_res_df$SNP[outliers_indices]
head(outlier_snps)

outlier_snps_df <- pcadapt_res_df[pcadapt_res_df$SNP %in% outlier_snps,]
write.table(outlier_snps_df, "pcadapt/output/outlier_snps.txt",
              row.names = FALSE,
  col.names = TRUE,
  quote = FALSE)
# Print the SNP IDs
length(outlier_snps)

# Save it
write.table(
  outlier_snps,
  file = here("pcadapt","output","SNPs_pcadapt.txt"),
  row.names = FALSE,
  quote = FALSE,
  col.names = FALSE,
  sep = "\n"
)
```

Plots

```
# Set colors for the chromosomes
color_vector <- colorRampPalette(brewer.pal(8, "Set3"))(19)  # Add or remove colors as needed.
names(color_vector) <- unique(pcadapt_res_df$Chromosome)  # Make sure unique(df_sub$Chromosome) gives all unique Chromosome values.

# Adjust the p-values using Benjamini-Hochberg method
padj <- p.adjust(pcadapt_res_df$pvalues,method="BH")

# Define significance level
alpha <- 0.05

# Get indices of significant SNPs
outliers_indices <- which(padj < alpha)

# Create a new 'highlight' column, initially set to FALSE
pcadapt_res_df$highlight <- FALSE

# Update the 'highlight' column to highlight these outlier SNPs
pcadapt_res_df$highlight[outliers_indices] <- TRUE

# Identify the SNP with the smallest p-value in each chromosome among the associated SNPs
min_pval_snps <- pcadapt_res_df |>
  filter(highlight) |>
  group_by(Chromosome) |>
  slice(which.min(pvalues))

# Custom label function
k_format <- function(x) {
  paste0(format(x / 1e6, big.mark = "", scientific = FALSE), "k")
}

# Create the plot
ggplot(pcadapt_res_df, aes(x = Position, y = -log10(pvalues), group = Chromosome)) +
  geom_line(aes(color = "#f4b41a"),
             data = subset(pcadapt_res_df, highlight == FALSE),
             size = 0.3) +
  geom_point(
    color = "magenta",
    data = subset(pcadapt_res_df, highlight == TRUE),
    size = .05
  ) +
  scale_color_manual(values = color_vector, guide = "none") +
  labs(title = "pcadapt urban vs rural", x = "Position", y = "-log10(p-value)", caption = "SNPs highlighted in magenta are significant after Benjamini-Hochberg adjustment (p<0.05).") +
  #facet_wrap(~ Chromosome, scales = "free_x") +
  scale_x_continuous(labels = k_format) +
  theme(panel.spacing = unit(.2, "lines"),
        plot.margin = unit(c(1, 1, 2, 2), "lines"),
        plot.caption = element_markdown(face = "italic", color = "#574E4E")) 
  # Annotate only the SNP with the smallest p-value for each chromosome among the associated SNPs
  # geom_text_repel(
  #   data = min_pval_snps,
  #   aes(label = SNP),
  #   size = 3,
  #   nudge_y = 0.01,
  #   segment.color = NA,
  #   max.overlaps = Inf # Set to 'Inf' to show all annotations
  # )

# Save the plot
ggsave(
  here(
    "output", "pcadapt.pdf"
  ),
  width  = 10,
  height = 5,
  units  = "in"
)

gg.manhattan.pcadapt <- function(df, col, title){
  # format df
  df.tmp <- df %>% 
    
    # Compute chromosome size
    group_by(chr) %>% 
    summarise(chr_len=max(midpos/1000000)) %>% # dividing pos by 2 to prevent integer overflow
    arrange(as.numeric(chr)) %>%
    
    # Calculate cumulative position of each chromosome
    mutate(tot=cumsum(chr_len)-chr_len) %>%
    select(-chr_len) %>%
    
    # Add this info to the initial dataset
    left_join(df, ., by=c("chr"="chr")) %>%
    
    # Add a cumulative position of each SNP
    #arrange(Chr, WinCenter) %>%
    mutate( poscum=midpos/1000000+tot) # dividing pos by 2 to prevent integer overflow
  
  # Add highlight and annotation information
 # mutate( is_highlight=ifelse(SNP %in% highlight, "TRUE", "FALSE")) %>%
  #mutate( is_annotate=ifelse(P < threshold, "yes", "no"))
  
  # get chromosome center positions for x-axis
  axisdf <- df.tmp %>% group_by(chr) %>% summarize(center=( max(poscum) + min(poscum) ) / 2 )
  
  ggplot(df.tmp, aes(x=poscum, y=-log10(pvalues))) +
    # Show all points
    geom_line(data=subset(df.tmp, highlight ==FALSE),color=col, linewidth=0.5) +
    ylim(0,0.5) +
    #scale_color_manual(values = rep(col, 22 )) +
    # Add highlighted points
    #geom_point(data=subset(df.tmp, highlight==TRUE), color="magenta", size=0.05)+
    # custom X axis:
    #scale_x_continuous( label = axisdf$Chr, breaks= axisdf$center ) +
    scale_y_continuous(expand = c(0, 0)) + # expand=c(0,0)removes space between plot area and x axis 
    
    # add axis titles
    ggtitle(paste0(title)) +
    labs(x = "Mb", y = "-log10(pvalues)")
  
  # add BH and bonferroni thresholds
  #geom_hline(yintercept=mean(df.tmp$Tajima))
  #geom_hline(yintercept = bh_threshold) + # BH (fdr)
  #geom_hline(yintercept = bonf_threshold, linetype="dashed") # bonferroni
  

  
  # Add label using ggrepel to avoid overlapping
  #geom_label_repel(data=df.tmp[df.tmp$is_annotate=="yes",], aes(label=as.factor(SNP), alpha=0.7), size=5, force=1.3) +
  
  # Custom the theme:
  #theme_pubr(legend = 'none')
}

pc_man <- pcadapt_res_df[c("Chromosome", "Position", "pvalues", "highlight")]
colnames(pc_man) <- c("chr", "midpos", "pvalues", "highlight")

gg.manhattan.pcadapt(pc_man,"#98FB98",'pcadapt urban vs. rural')+
  geom_hline(aes(yintercept=-log10(0.05)), color='black', linewidth=0.3, linetype='dashed')

ggsave(filename=paste('pcadapt_genome_highlight',".pdf",sep=""), device='pdf',   
  width  = 8,
  height = 5,
  units  = "in")

```

qqplot 

```
plot(pcadapt_res, option = "qqplot")
```

Choosing a cutoff for outlier detection

q-values

```
qval <- qvalue(pcadapt_res$pvalues)$qvalues
alpha <- 0.05
outliers <- which(qval < alpha)
length(outliers)
```

Benjamini-Hochberg Procedure

```
padj <- p.adjust(pcadapt_res$pvalues,method="BH")
alpha <- 0.05
outliers <- which(padj < alpha)
length(outliers)
```

Bonferroni correction

```
padj <- p.adjust(pcadapt_res$pvalues,method="bonferroni")
alpha <- 0.05
outliers <- which(padj < alpha)
length(outliers)

# Get the SNP IDs of the outliers
outlier_snps <- pcadapt_res_df$SNP[outliers]

# Print the SNP IDs
length(outlier_snps)

```

Loadings

```
par(mfrow = c(2, 2))
for (i in 1:2)
  plot(pcadapt_res$loadings[, i], pch = 19, cex = .3, ylab = paste0("Loadings PC", i))
```


#### Fst at MC1R-indel locus

Data required for this analyis are found in Table S1. Need individual id, MC1R-indel genotypes, population (urban, rura), and morph (melanic, gray)

```
# Treating the MC1R 24bp deletion like one locus, coding the genotype for each
# individual we want to calculate the weighted FST values for each comparison
# codes for pop and morph:
# rural - 1, urban - 2
# gray - 1, black - 2
# MC1R genotypes
# a/a - 11
# a/𝚫24 - 12
# 𝚫24/𝚫24 - 22
```

Libraries and data

```
#### Libraries ----
library(tidyverse)  # tidyverse includes dplyr and other useful packages
library(hierfstat)
library(ggpubr)
library(HardyWeinberg)

# Load the data if it's an RData file, otherwise read from CSV
# load('mc1rfst.RData')
data_all <- read.csv("Syracuse_MC1R_genotypes.csv")

### subset groups based on provided criteria
black <- data_all %>% filter(morph == '2')
grayurb <- data_all %>% filter(pop == '2' & morph == '1')
rural <- data_all %>% filter(pop == '1')
urban <- data_all %>% filter(pop == '2')

### comparisons for different groups
hab <- rbind(urban, rural) %>% select(pop, mc1r)
morph <- rbind(black, grayurb) %>% select(morph, mc1r)
morph_rural <- rbind(black, rural) %>% select(morph, mc1r)
```

Hardy-Weinberg test

```
urb_hwe <-c(92,50,10)
rur_hwe <- c(44,0,0)
# Hardy Weinberg exact test for urban population
HWExact(urb_hwe, verbose = TRUE)
# Hardy Weinberg exact test for rural population
HWExact(rur_hwe, verbose = TRUE)

# Haldane Exact test for Hardy-Weinberg equilibrium (autosomal)
# using standard (SELOME) p-value
# sample counts: n =  92 n =  50 n =  10 
# H0: HWE (D==0), H1: D <> 0 
# D =  -1.940789 p-value =  0.3639823
```

Calculate weighted FST - urban vs. rural

```
# Calculate FST for initial comparisons
weighted_fst_hab <- wc(hab)
weighted_fst_morph <- wc(morph)
weighted_fst_morph_rural <- wc(morph_rural)

#### Sampling Bias Estimator ----
num_iterations <- 10000
results <- data.frame(black = integer(num_iterations), 
                      grayurb = integer(num_iterations),
                      percent_sampled_black = numeric(num_iterations),
                      fst_wc = numeric(num_iterations),
                      fst = numeric(num_iterations))

# Initialize the progress bar
pb <- txtProgressBar(min = 0, max = num_iterations, style = 3)

# Loop through each iteration
for (i in 1:num_iterations) {
  
  # Generate a random sampling percentage drawn from posterior distribution
  # of percent melanic at city center from Cosentino et al. 2023 Ecol Evol
  sampling_percent <- rnorm(1, mean = 0.47524163, 0.03763988)
  
  # Calculate the number of individuals to sample based on the percentage
  # Use 44 to match rural sample size?
  num_to_sample_black <- ceiling(44 * sampling_percent)
  num_to_sample_grayurb <- 44 - num_to_sample_black
  
  # Randomly sample individuals from the dataframe
  sampled_indices_black <- sample(nrow(black), num_to_sample_black, replace = FALSE)
  sampled_indices_grayurb <- sample(nrow(grayurb), num_to_sample_grayurb, replace = FALSE)
  
  sampled_black <- black[sampled_indices_black, ]
  sampled_grayurb <- grayurb[sampled_indices_grayurb, ]
  
  # Combine the sampled individuals for comparison
  hab_sampled <- rbind(sampled_black, sampled_grayurb, rural) %>% select(pop, mc1r)
  fst_wc <- wc(hab_sampled)
  basic <- basic.stats(hab_sampled)
  fst <- basic$overall[7]  # Ensure this index is correct for FST
  
  # Store the results
  results[i, ] <- c(num_to_sample_black, num_to_sample_grayurb, 
                    sampling_percent * 100, fst_wc$FST, fst)
  
  # Update the progress bar
  setTxtProgressBar(pb, i)
}

close(pb)  # Close the progress bar after the loop

#####summary#####

# Calculate the means
mean.fst <- mean(results$fst)
mean.fst.wc <- mean(results$fst_wc)

# Calculate the 95% confidence interval
ci.fst <- quantile(results$fst, c(0.025, 0.975))
ci.fst.wc <- quantile(results$fst_wc, c(0.025, 0.975))
```

Summary plots

```
fst_hist <- ggplot(data=results)+
  geom_histogram(aes(x=fst), bins=40, color="black", fill="#005AB5")+
  geom_vline(xintercept = mean.fst, colour='#DC3220')+
  geom_vline(xintercept = ci.fst[1], colour='#DC3220', linetype='dashed')+
  geom_vline(xintercept = ci.fst[2], colour='#DC3220', linetype='dashed')+
  xlim(0,0.3)+
  labs(y="Count")+
  labs(x=expression(bold("F"["ST"])))+
  theme(
    panel.background = element_rect(
      fill = "white", 
      linewidth = 4, 
      colour = "white"
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.2),
    panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold"),
    axis.text.y = element_text(size = 10,face = "bold"),
    axis.title = element_text(size = 10, face = "bold")
  )
fst_hist

fst_wc_hist <- ggplot(data=results)+
  geom_histogram(aes(x=fst_wc), bins=40, color="black", fill="#005AB5")+
  geom_vline(xintercept = mean.fst.wc, colour='#DC3220')+
  geom_vline(xintercept = ci.fst.wc[1], colour='#DC3220', linetype='dashed')+
  geom_vline(xintercept = ci.fst.wc[2], colour='#DC3220', linetype='dashed')+
  xlim(0,0.5)+
  labs(y="Count")+
  labs(x=expression(bold("F"["ST"]~"(WC)")))+
  theme(
    panel.background = element_rect(
      fill = "white", 
      linewidth = 4, 
      colour = "white"
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.2),
    panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold"),
    axis.text.y = element_text(size = 10,face = "bold"),
    axis.title = element_text(size = 10, face = "bold")
  )
fst_wc_hist

# Plot histogram of the percentage of melanics sampled
sampling_hist <- ggplot(data=results)+
  geom_histogram(aes(x=percent_sampled_black), bins=40, color="black", fill="#005AB5")+
  xlab("% Urban Melanic")+
  ylab("Count")+
  ylim(0,800)+
  theme(
    panel.background = element_rect(
      fill = "white", 
      linewidth = 4, 
      colour = "white"
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.2),
    panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold"),
    axis.text.y = element_text(size = 10,face = "bold"),
    axis.title = element_text(size = 10, face = "bold")
  )
sampling_hist

ggarrange(fst_hist, fst_wc_hist, sampling_hist,
          ncol = 3, nrow = 1) %>%
  ggsave(filename=paste('mc1r_sampling_fst',".png",sep=""), device='png', height = 4.75, width = 13.5, units = "in")

```

Calculate weighted FST - melanic vs. gray

```
### black vs. gray
num_iterations <- 10000
results_morph <- data.frame(black = integer(num_iterations), 
                      grayurb = integer(num_iterations),
                      percent_sampled_black = numeric(num_iterations),
                      fst_wc = numeric(num_iterations),
                      fst = numeric(num_iterations))

# Initialize the progress bar
pb <- txtProgressBar(min = 0, max = num_iterations, style = 3)
# Loop through each iteration
for (i in 1:num_iterations) {
  
  # Generate a random sampling percentage drawn from posterior distribution
  # of percent melanic at city center from Cosentino et al. 2023 Ecol Evol
  sampling_percent <- rnorm(1, mean = 0.47524163, 0.03763988)
  
  # Calculate the number of individuals to sample based on the percentage
  # Use 44 to match rural sample size?
  num_to_sample_black <- ceiling(50 * sampling_percent)
  num_to_sample_grayurb <- 50 - num_to_sample_black
  
  # Randomly sample individuals from the dataframe
  sampled_indices_black <- sample(nrow(black), num_to_sample_black, replace = FALSE)
  sampled_indices_grayurb <- sample(nrow(grayurb), num_to_sample_grayurb, replace = FALSE)
  
  sampled_black <- black[sampled_indices_black, ]
  sampled_grayurb <- grayurb[sampled_indices_grayurb, ]
  
  # Combine the sampled individuals for comparison
  morph_sampled <- rbind(sampled_black, sampled_grayurb) %>% select(morph, mc1r)
  fst_wc <- wc(morph_sampled)
  basic <- basic.stats(morph_sampled)
  fst <- basic$overall[7]  # Ensure this index is correct for FST
  
  # Store the results
  results_morph[i, ] <- c(num_to_sample_black, num_to_sample_grayurb, 
                    sampling_percent * 100, fst_wc$FST, fst)
  
  # Update the progress bar
  setTxtProgressBar(pb, i)
}

close(pb)  # Close the progress bar after the loop

# Calculate the means
mean.fst_morph <- mean(results_morph$fst)
mean.fst.wc_morph <- mean(results_morph$fst_wc)

# Calculate the 95% confidence interval
ci.fst_morph <- quantile(results_morph$fst, c(0.025, 0.975))
ci.fst.wc_morph <- quantile(results_morph$fst_wc, c(0.025, 0.975))
```

Summary plots - melanic vs. gray

```
fst_hist_morph <- ggplot(data=results_morph)+
  geom_histogram(aes(x=fst), bins=40, color="black", fill="#005AB5")+
  geom_vline(xintercept = mean.fst_morph, colour='#DC3220')+
  geom_vline(xintercept = ci.fst_morph[1], colour='#DC3220', linetype='dashed')+
  geom_vline(xintercept = ci.fst_morph[2], colour='#DC3220', linetype='dashed')+
  #xlim(0,0.3)+
  labs(y="Count")+
  labs(x=expression(bold("F"["ST"])))+
  theme(
    panel.background = element_rect(
      fill = "white", 
      linewidth = 4, 
      colour = "white"
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.2),
    panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold"),
    axis.text.y = element_text(size = 10,face = "bold"),
    axis.title = element_text(size = 10, face = "bold")
  )
fst_hist_morph

fst_wc_hist_morph <- ggplot(data=results_morph)+
  geom_histogram(aes(x=fst_wc), bins=40, color="black", fill="#005AB5")+
  geom_vline(xintercept = mean.fst.wc_morph, colour='#DC3220')+
  geom_vline(xintercept = ci.fst.wc_morph[1], colour='#DC3220', linetype='dashed')+
  geom_vline(xintercept = ci.fst.wc_morph[2], colour='#DC3220', linetype='dashed')+
  #xlim(0,0.5)+
  labs(y="Count")+
  labs(x=expression(bold("F"["ST"]~"(WC)")))+
  theme(
    panel.background = element_rect(
      fill = "white", 
      linewidth = 4, 
      colour = "white"
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.2),
    panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold"),
    axis.text.y = element_text(size = 10,face = "bold"),
    axis.title = element_text(size = 10, face = "bold")
  )
fst_wc_hist_morph

# Plot histogram of the percentage of melanics sampled
sampling_hist_morph <- ggplot(data=results_morph)+
  geom_histogram(aes(x=percent_sampled_black), bins=40, color="black", fill="#005AB5")+
  xlab("% Urban Melanic")+
  ylab("Count")+
  ylim(0,800)+
  theme(
    panel.background = element_rect(
      fill = "white", 
      linewidth = 4, 
      colour = "white"
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.2),
    panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold"),
    axis.text.y = element_text(size = 10,face = "bold"),
    axis.title = element_text(size = 10, face = "bold")
  )
sampling_hist_morph

ggarrange(fst_hist_morph, fst_wc_hist_morph, sampling_hist_morph,
          ncol = 3, nrow = 1) %>%
  ggsave(filename=paste('mc1r_sampling_fst_morph',".png",sep=""), device='png', height = 4.75, width = 13.5, units = "in")

```

