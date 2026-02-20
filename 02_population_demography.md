## 2 - Population demography

#### Relatedness

```
# Input
squirrel_pruned_maf05.mafs.gz - maf file generated from ANGSD
squirrel_pruned_maf05_noscaf.beagle.gz - beagle file from ANGSD
meta.info - metadata file with individual id, population, morph
```

Get allele frequency from maf file for all samples, urban and rural groups

```
zcat squirrel_pruned_maf05.mafs.gz | cut -f7 |sed 1d > pruned.freq

zcat squirrel_pruned_maf05_rural.mafs.gz | cut -f7 |sed 1d > pruned_rural.freq

zcat squirrel_pruned_maf05_urban.mafs.gz | cut -f7 |sed 1d > pruned_urban.freq
```

Run NGSRelate

```
# set totals for individuals
ind_all=46
ind_rural=20
ind_urban=26

NGS=path/to/installed_software

module load Python; $NGS/ngsRelate/ngsRelate -G squirrel_pruned_maf05_noscaf.beagle.gz -f pruned.freq -n $ind_all -z ind_all.txt -p 8 -O squirrel_pruned_all
module load Python; $NGS/ngsRelate/ngsRelate -G squirrel_pruned_maf05_noscaf_rural.beagle.gz -f pruned_rural.freq -n $ind_rural -z ind_rural.txt -p 8 -O squirrel_pruned_rural
module load Python; $NGS/ngsRelate/ngsRelate -G squirrel_pruned_maf05_noscaf_urban.beagle.gz -f pruned_urban.freq -n $ind_urban -z ind_urban -p 8 -O squirrel_pruned_urban
```

Bring into R to visualize

```
##### load required packages #####
library(data.table)
library(tidyverse)
library(ggplot2)
library(ggthemr)
library(ggbeeswarm)
library(ggstatsplot)

```

Plot
```
#### ggplot theme ####
ggthemr('flat')

#### read in relatedness data and metadata #####
files_relate <- list.files(path = "./", pattern = "^squirrel_pruned")
data_relate <- lapply(files_relate, fread)
meta <- fread('meta.info', header = TRUE) # meta data file

#data_relate[[1]] = all samples against overall genetic background
#data_relate[[2]] = rural samples against overall genetic background
#data_relate[[3]] = urban samples against urban genetic background

data_relate[[1]]$background <- 'overall'
data_relate[[2]]$background <- 'rural'
data_relate[[3]]$background <- 'urban'

#### add colony assignment column to each data table in list ####
## for both samples being compared in each row ##
## ida colony ##
# merge data tables (data_relate) and data frame (meta) by sample name #
data_relate <- data_relate %>% lapply(function(x) merge(x, meta, by.x = "ida", by.y = 'ind', all.x=TRUE))
data_relate <- data_relate %>% lapply(function(x) merge(x, meta, by.x = "idb", by.y = 'ind', all.x=TRUE))

#### generate plots ####
## overall plot ##
# Create a combined plot of relatedness with all data tables #
data_relate_alldf <- rbindlist(data_relate)
 data_relate_alldf %>% 
  ggplot(aes(x=background,y=rab)) +
  #geom_point(aes(), size=2, position = position_jitter(seed=54)) +
  geom_quasirandom() +
  #scale_color_manual(values = colors) +
  ylim(0,1) +
  ylab(expression(bold('Pairwise relatednesss (r'[ab]*')'))) +
  xlab(expression(bold('Genetic background of comparison')))

ggsave("squirrel_relatedness.png", width = 7, height = 5)

data_relate_alldf %>%
  group_by(background) %>%
  summarise(avg = mean(rab), n = n(), 
            sd = sd(rab), se = sd/sqrt(n))
## overall plot stats ##
data_relate_hab <- data_relate[c(2,3)]
data_relate_habdf <- rbindlist(data_relate_hab)
hab_compare_box <- data_relate_habdf %>%
  ggbetweenstats(x = background, y = rab, type = 'np')
hab_compare_box
```

#### Admixture and covariance matrix estimation

PCAngsd to generate covariance matrix

```
# Input
squirrel_pruned_maf05_noscaf.beagle.gz - beagle file produced by ANGSD
ind_all.txt - list of individuals
```

```
# run pcangsd
pcangsd --beagle squirrel_pruned_maf05_noscaf.beagle.gz \
	--admix \
	--admix_auto 50000 \
	--admix_seed 44 \
	--threads 10 \
	--tree \
	--tree_samples ind_all.txt \
	--inbreed_sites \
	--inbreed_samples \
	--out squirrel_pruned_maf05_noscaf
```

PCA

Bring PCAngsd covariance matrix into R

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
library(dplyr)
```

Read in the covariance matrix and the meta-data
```
# load metadata #
meta <- read.table("meta.info",head=T) # meta data includes individual id, population, morph

# load covariance matrix #
cov_mat <- as.matrix(read.table("squirrel_pruned_maf05_noscaf.cov"))

```

Perform the PCA
```
# perform PCA uisng dudi.pca#
pca <- dudi.pca(cov_mat, scale=FALSE, scannf=FALSE, nf=500)

```


Make Plots

```
# extract axes and eigenvalues for plotting #
# axes
pca_axes <- pca$li

# eigenvalues
pca_eig <- as.data.frame(pca$eig)

# name them
names(pca_eig) <- c('value')

# create the row number
pca_eig <- pca_eig %>%
  mutate(row = row(pca_eig[1]))

# make the eigenvalues a dataframe to plot
eig_plot <- ggplot(data=pca_eig, aes(x=row, y=value))+
  geom_bar(stat = "identity")+
  theme_classic()

# plot the eigenvalues. This tells you about the cumulative explanation of variance for each PCA
eig_plot

# make it a grob object so it can be an inset
inset <- ggplotGrob(eig_plot)

# plot the PCA with an inset of the eigenvalues#
pca_axes %>% ggplot(aes(x=Axis1,y=Axis2,color=meta$pop)) +
  geom_point(aes(shape=meta$morph), size = 4)+
#  geom_text(aes(label = meta$ind),hjust=-0.2,vjust=0)+
  theme_pubr(legend = 'right')+
  annotation_custom(
    grob = inset,
    xmin = 0.1, xmax = 0.7, ymin = -0.6, ymax = -0.25)+  # Adjust coordinates to position the inset plot
  theme(legend.title=element_blank())+
  xlab(paste("Axis 1 (", round(pca_eig$value[[1]]*100, 2), "%)", sep = ""))+
  ylab(paste("Axis 2 (", round(pca_eig$value[[2]]*100, 2), "%)", sep = ""))

# ggsave will save the last plot loaded
 ggsave(filename="output/squirrel_PCA1_2.png", device='png', width = 9, height = 7, units = "in")

 # plot the PCA with an inset of the eigenvalues#
pca_axes %>% ggplot(aes(x=Axis1,y=Axis3,color=meta$pop)) +
  geom_point(aes(shape=meta$morph), size = 4)+
#geom_text(aes(label = meta$ind),hjust=-0.2,vjust=0)+
  theme_pubr(legend = 'right')+
  # annotation_custom(
  #   grob = inset,
  #   xmin = -0.05, xmax = 0.7, ymin = -1.35, ymax = -0.65)+  # Adjust coordinates to position the inset plot
  theme(legend.title=element_blank())+
  xlab(paste("Axis 1 (", round(pca_eig$value[[1]]*100, 2), "%)", sep = ""))+
  ylab(paste("Axis 3 (", round(pca_eig$value[[3]]*100, 2), "%)", sep = ""))

# ggsave will save the last plot loaded
 ggsave(filename="output/squirrel_PCA1_3.png", device='png', width = 9, height = 7, units = "in")
 
```

DAPC - Find the K means clusters

First we find the clusters we want. Let's say we want to retain all PCs - say 50

```

# Use the find.clusters on the covariance matrix. Then choose the K with lowest BIC before increase #
grp1 <- find.clusters(cov_mat, max.n.clust=8, n.pca = 50,
                      dudi = pca, perc.pca = 100, n.iter=1e6,
                      n.start=1500) # chose 2 clusters because our hypothesis is that there should be two: urban and rural. 

# see individuals within the clusters #
meta$dapc_cluster <- grp1$grp
# you can take a look at the meta file now and see if urban and rural individuals are clustering together

```

Cross-validation of DAPC

```
# optimize pc's #
set.seed(999)
dapc_opt <- xvalDapc(cov_mat, meta$pop, n.rep = 1000, xval.plot = FALSE)

# check the optimum number
dapc_opt[-1] # 15 pc's optimal

```

Plot the DAPC
```
# we use adegenet to plot the dapc object and save it#
png(file = "output/squirrel_DAPC.png", bg = "transparent", width = 600, height = 480, units = "px",)
scatter(dapc_opt$DAPC, posi.da="top", scree.da=TRUE, scree.pca=TRUE, posi.pca="top", pch=20, clab=1, leg=FALSE,
        cell=0, cex=2.5, cstar=0, solid=.5)
dev.off()

```

Admixture plots

```
#### load required libraries ####
library(adegenet)

## for pophelper see installation at https://www.royfrancis.com/pophelper/
library(pophelper)

# load metadata #
meta <- read.table("input/meta.info",head=T)

# load pcangsd assignments #
q_file <- readQ('squirrel_pruned_maf05_noscaf.admix.2.Q')
q_df <- data.frame(q_file)

# change column names
colnames(q_df) <- c('urban', 'rural')

# create plot groupings #
pop <- meta[,c(1,2)]
morph <- meta[,c(1,3)]

# combine with dataframe
q_df_pop <- cbind(q_df, pop)

# show k value on side of plot #
fn1 <- function(x) attr(x,"k")
spnames <- paste0("K=", sapply(q_file, fn1))

# cluster colors (= K) #
funky <- funky(2)

# plot by habitat #
plotQ(q_file, exportpath ='output/', imgtype = 'pdf', font='sans', clustercol = funky,
      grplab = pop, selgrp = 'pop', ordergrp = TRUE, grplabcol = 'black',
      grplabsize = 4, grplabangle = -90, barbordersize = .05, barbordercolour = 'black',
      divcol = 'black', divtype = 1, divsize = 0.5, splab = spnames[1], splabcol = 'black',
      linecol = 'black', pointcol = 'black', outputfilename = 'dc_hab_admix', height = 20, width = 30)

# plot by morph #
plotQ(q_file, exportpath = 'output/', imgtype = 'pdf', font='sans', clustercol = funky,
      grplab = morph, selgrp = 'morph', ordergrp = TRUE, grplabcol = 'black',
      grplabsize = 4, grplabangle = -90, barbordersize = .05, barbordercolour = 'black',
      divcol = 'black', divtype = 1, divsize = .5, splab = spnames[1], splabcol = 'black',
      linecol = 'black', pointcol = 'black', outputfilename = 'dc_morph_admix', height = 20, width =30)
```

IBD Mantel Test

```
# Input
squirrel_pruned_maf05_chr.vcf.gz - vcf file of pruned SNPs
meta.info.txt - metadata file with individual id, population, morph
```

R libraries and software

```
### Packages ----
libs <- c('ade4','data.table','tidyverse', 'adegenet','ggplot2', 'ggpubr',
          'parallel', 'purrr', 'plyr', 'vcfR', 'here', 'dartR')
lapply(libs, require, character.only = TRUE)
```

Import the data

```
# Read your vcf file
whole <- read.vcfR("squirrel_pruned_maf05_chr.vcf.gz")

# read in meta data
meta <- read.table(here("input", "meta.info.txt"), header = T)

# list of individuals in urban pop
urban_ind <- meta$ind[meta$pop == 'urban']
# list of individuals in rural pop
rural_ind <- meta$ind[meta$pop == 'rural']

# get lat lon for later
coords <- meta[,4:5]

# convert vcfs to genlight objects for use in adegenet
gl <- vcfR2genlight(whole)

# add populations 
gl.pop <- gl.define.pop(gl, ind.list = rural_ind, new = 'rural')
gl.pop <- gl.rename.pop(gl.pop, old = "pop1", new = 'urban')

#check
popNames(gl.pop)
nPop(gl.pop)

saveRDS(gl.pop, file = "input/gl_pop.RDS")
```

use dartR to calculate isolation-by-distance

```
Dgen <- dist.genpop(ibd[[1]],method=2)
Dgeo <- dist(albo2_subset$other$xy)
mantel.test <- mantel.randtest(ibd[[1]]$Dgen,ibd[[1]]$Dgeo)

# read in the genlight file
gl.pop <- readRDS("input/gl_pop.RDS")
str(gl.pop)

# read in meta data
meta <- read.table("meta.info.txt", header = T)
# get lat lon for later
coords <- meta[,4:5]

ibd <- gl.ibd(gl.pop, distance = 'euclidean', coordinates = coords, paircols = 'pop')
ibd <- gl.ibd(gl.pop, distance = 'euclidean', coordinates = coords)
mantel.test <- mantel.randtest(ibd$Dgen,ibd$Dgeo)
mantel.test

```
Plot the ibd information and save the mantel test results
```
# necessary funcitons and objects from dartR code
Legend <- col2 <- NA  #ggplot bug
            cols <- which(lower.tri(as.matrix(ibd$Dgen)), arr.ind = TRUE)
            c1 <- cols[, 2]
            c2 <- cols[, 1]
            cn <- pop(gl.pop)
            
res <-data.frame(Dgen = as.numeric(ibd$Dgen),
                    Dgeo = as.numeric(ibd$Dgeo),
                    Legend = cn[c1],
                    col2 = cn[c2])
Dgeo_trans = "Dgeo"
Dgen_trans = "Dgen"

# Mantel test and save results
manteltest <- vegan::mantel(ibd$Dgen, ibd$Dgeo, na.rm = TRUE, permutations = 999)
sink(file = "output/manteltest.txt")
manteltest

lm_eqn <-function(df,
                  r = manteltest$statistic,
                  pp = manteltest$signif) {
                  m <- lm(Dgen ~ Dgeo, df)
                  eq <-substitute(italic(y) == a + b %.% italic(x) * "," ~ ~ italic(R) ^ 2 ~ "=" ~ r2 * "," ~ ~ italic(p) ~ "=" ~ pp,
                  list(a = format(unname(coef(m)[1]),
                                  digits = 2),
                            b = format(unname(coef(m)[2]), digits = 2),
                            r2 = format(summary(m)$r.squared, digits = 3),
                            pp = format(pp, digits = 3)
                        )
                    )
                as.character(as.expression(eq))
            }

# plot
  ggplot(res) + 
    geom_point(aes(Dgeo, Dgen, col = Legend), size = 2) + 
    #geom_point(aes(Dgeo, Dgen, col = col2), size = 2) + 
    geom_point(aes(Dgeo, Dgen),size = 2,shape = 1) + 
    geom_smooth(aes(x = Dgeo, y = Dgen),method = "lm", se = TRUE, colour = "black") + 
    guides(size = "none",color = guide_legend(title = "Populations")) + 
    ylab(Dgen_trans) + 
    annotate("text",label = lm_eqn(res), 
              x = Inf,
              y = -Inf, 
              parse = TRUE,
              hjust = 1.05,
              vjust = 0) +
    xlab(Dgeo_trans)

  ggsave("output/ibd.png", width = 8, height = 6, units = "in")

```



#### Tajima's D and pi 

```
#Input
# saf files generated in ANGSD (example given for chr1)
# one saf file per populaiton/group comparison (urban, rural, blackurb, grayurb)

1_urban.saf.idx
1_rural.saf.idx
1_blackurb.saf.idx
1_grayurb.saf.idx
```

Generate sfs using winsfs

```
winsfs --verbose --threads 12 --seed 33 1_urban.saf.idx > 1_urban.sfs; winsfs view --fold 1_urban.sfs > 1_urban.sfs.folded
winsfs --verbose --threads 12 --seed 33 1_rural.saf.idx > 1_rural.sfs; winsfs view --fold 1_rural.sfs > 1_rural.sfs.folded
winsfs --verbose --threads 12 --seed 33 1_blackurb.saf.idx > 1_blackurb.sfs; winsfs view --fold 1_blackurb.sfs > 1_blackurb.sfs.folded
winsfs --verbose --threads 12 --seed 33 1_grayurb.saf.idx > 1_grayurb.sfs; winsfs view --fold 1_grayurb.sfs > 1_grayurb.sfs.folded

```

Calculate thetas using the sfs files

```
module load angsd; realSFS saf2theta -fold 1 -sfs 1_urban.sfs.folded -outname 1_urban 1_urban.saf.idx
module load angsd; realSFS saf2theta -fold 1 -sfs 1_rural.sfs.folded -outname 1_rural 1_rural.saf.idx
module load angsd; realSFS saf2theta -fold 1 -sfs 1_blackurb.sfs.folded -outname 1_blackurb 1_blackurb.saf.idx
module load angsd; realSFS saf2theta -fold 1 -sfs 1_grayurb.sfs.folded -outname 1_grayurb 1_grayurb.saf.idx
```

Calculate stats for thetas

```
module load angsd; thetaStat do_stat 1_urban.thetas.idx -win 50000 -step 10000 -outnames 1_urban
module load angsd; thetaStat do_stat 1_rural.thetas.idx -win 50000 -step 10000 -outnames 1_rural
module load angsd; thetaStat do_stat 1_blackurb.thetas.idx -win 50000 -step 10000 -outnames 1_blackurb
module load angsd; thetaStat do_stat 1_grayurb.thetas.idx -win 50000 -step 10000 -outnames 1_grayurb

```

Plots in R

Load in required libraries
```
#### load required packages ####
library(data.table)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(ggstatsplot)
library(ggbeeswarm)
library(gtools)
library(adegenet)
library(writexl)
library(ade4)
library(adegenet)
library(parallel)
```

Read in the data
```
## read in sliding window data for rural and urban pops ##

#rural
files_rural <- list.files(path = "rural", pattern = ".pestPG", full.names = TRUE)
temp_rural <- lapply(files_rural, fread)
data_rural <- rbindlist(temp_rural)
data_rural$pop <- 'rural'

# keep only chromosomes
data_rural_chr <- data_rural %>% 
  filter(!str_detect(Chr,'^C')) %>%
  arrange(as.numeric(Chr))

#urban
files_urban <- list.files(path = "urban", pattern = ".pestPG", full.names = TRUE)
temp_urban <- lapply(files_urban, fread)
data_urban <- rbindlist(temp_urban)
data_urban$pop <- 'urban'

# keep only chromosomes
data_urban_chr <- data_urban %>% 
  filter(!str_detect(Chr,'^C')) %>%
  arrange(as.numeric(Chr))

#blackurb
files_blackurb <- list.files(path = "blackurb", pattern = ".pestPG", full.names = TRUE)
temp_blackurb <- lapply(files_blackurb, fread)
data_blackurb <- rbindlist(temp_blackurb)
data_blackurb$pop <- 'blackurb'

# keep only chromosomes
data_blackurb_chr <- data_blackurb %>% 
  filter(!str_detect(Chr,'^C')) %>%
  arrange(as.numeric(Chr))

#grayurb
files_grayurb <- list.files(path = "grayurb", pattern = ".pestPG", full.names = TRUE)
temp_grayurb <- lapply(files_grayurb, fread)
data_grayurb <- rbindlist(temp_grayurb)
data_grayurb$pop <- 'grayurb'

# keep only chromosomes
data_grayurb_chr <- data_grayurb %>% 
  filter(!str_detect(Chr,'^C')) %>%
  arrange(as.numeric(Chr))

```

Add nucleotide diversity column (pi) and do global calculations

```
# pairwise theta (tP) / number of sites on chr (nSites) #
calculate_pi <- function(data_frame) {
  pi <- data_frame$tP/data_frame$nSites
}

data_urban_chr$pi <- calculate_pi(data_urban_chr)
data_rural_chr$pi <- calculate_pi(data_rural_chr)
data_blackurb_chr$pi <- calculate_pi(data_blackurb_chr)
data_grayurb_chr$pi <- calculate_pi(data_grayurb_chr)

# calculate global nucleotide diversity for each subset #
calculate_pi_global <- function(data_frame) {
  pi_global <- sum(data_frame$tP)/sum(data_frame$nSites)
}

blackurb_pi <- calculate_pi_global(data_blackurb_chr)
rural_pi <- calculate_pi_global(data_rural_chr)
urban_pi <- calculate_pi_global(data_urban_chr)
grayurb_pi <- calculate_pi_global(data_grayurb_chr)

# calculate the median Tajima's D for each subset
blackurb_taj <- median(data_blackurb_chr$Tajima)
rural_taj <- median(data_rural_chr$Tajima)
urban_taj <- median(data_urban_chr$Tajima)
grayurb_taj <- median(data_grayurb_chr$Tajima)

```

Create one dataframe with all groups
```
# one df with all subsets #
data_all <- rbind(data_blackurb_chr, data_grayurb_chr, 
                         data_rural_chr, data_urban_chr)
```

Plot pi and Tajima's D comparison between subsets

Note: these plots are huge due to the massive number of points. Do not attempt to view in R it will crash. Instead, save the plot as a png and view there, or use %>% sample_frac(0.01) to test plot parameters

```
### plot pi comparison between subsets 
pi_comparison <- data_all %>% mutate(pop = fct_relevel(pop, 'blackurb','grayurb', 'urban', 'rural')) %>%
  ggbetweenstats(x = pop, y = pi, type = 'np', conf.level = 0.99, pairwise.display = "none",
                 xlab = "", ylab = expression(bold('Nucleotide diversity ('*pi*')')), results.subtitle = F, centrality.label.args = list(nudge_y = 0.05),
                 ggplot.component = list(ggplot2::theme(axis.text.x = element_text(size = 10, face="bold"))))

## plot tajima's d comparison between subsets ##
tajima_comparison <- data_all %>% mutate(pop = fct_relevel(pop, 'blackurb','grayurb', 'urban', 'rural')) %>%
  ggbetweenstats(x = pop, y = Tajima, type = 'np', conf.level = 0.99, pairwise.display = "none",
                 xlab = "", ylab = "Tajima's D", results.subtitle = F, centrality.label.args = list(nudge_y = 0.25),
                 ggplot.component = list(ggplot2::theme(axis.text.x = element_text(size = 10, face="bold"))))

### Save the plots
ggarrange(tajima_comparison,
          pi_comparison,
          ncol = 1, nrow = 2) %>%
  ggsave(filename=paste('tajd_pi_stats',".png",sep=""), device='png', height = 11, width = 8.5, units = "in")

```


#### Demographic models - data prep

First we use EasySFS to identify projection values for construction of the site frequency spectrum

```
#Input
# a vcf random sample of 1% of sites per chromosome (example given for chr1)
1_subset_all.vcf.gz

```

EasySFS preview

```
#This requires a pops_squrrel.txt file with the path to bams and the population each sample belongs to
module load miniconda; conda activate easySFS; easySFS/easySFS.py -i /1_subset_all.vcf.gz -p pops_squirrel.txt -a --preview"

```

From the EasySFS preview output, find the projection for each population that maximizes the number of sites. This will be put into the next step.

Convert into SFS using projection values

```
## rural 36, urban 42 - PUT URBAN FIRST IT NEEDS TO BE DEME 0
module load miniconda; conda activate easySFS; easySFS/easySFS.py -i 1_subset_all.vcf.gz -p pops_dc.txt -a --proj=42,36 -o easysfs_final/1_subset/ -f

```
This output will produce a matrix for each chromsome we need to combine them. The combined matrix all_subset_jointMAFpop1_0.obs file will be used for fastsimcoal2 in the next step.

#### Demographic models - build models

We are going to run the demographic models in 2 phases: the first phase will be to text migration. We will run 4 models: no migration, 2-way migration, 1-way urban->rural, 1-way rural->urban

After we have determined the best migration scenario that fits the data we will do the second phase of models for bottlenecks: no bottleneck, bottleneck in both pops, bottleneck in urban, bottleneck in rural

The second phase of models will also include the best migration scenario for all models.

This code follows the tutorial from: https://speciationgenomics.github.io/fastsimcoal2/

##### 1. Migration

For each migration model we do 100 runs and each run will do 200000 simulations

```

## No migration
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../no_migration.est ../no_migration.tpl ../no_migration_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile no_migration.tpl --estfile no_migration.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_no_mig.txt

## 2-way migration
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../2way.est ../2way.tpl ../2way_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile 2way.tpl --estfile 2way.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_2way.txt

## urban -> rural migration only
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../urb_to_rural.est ../urb_to_rural.tpl ../urb_to_rural_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile urb_to_rural.tpl --estfile urb_to_rural.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_urb_to_rur.txt

## rural -> urban migration only
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../rural_to_urb.est ../rural_to_urb.tpl ../rural_to_urb_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile rural_to_urb.tpl --estfile rural_to_urb.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_rur_to_urb.txt
```

Use custom scripts from https://speciationgenomics.github.io/fastsimcoal2/ to determine best run and model selection using AIC

##### 2. Bottleneck

We find that 2-way migration between urban and rural environments is the best fitting migration scenario for the data.

Now we will test bottlneck scenarios using 2-way migration included. For each migration model we do 100 runs and each run will do 200000 simulations

```
## rural bottleneck 2-way migration
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../rural_bottle_2way.est ../rural_bottle_2way.tpl ../rural_bottle_2way_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile rural_bottle_2way.tpl --estfile rural_bottle_2way.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_rur_bottle_2way.txt

## rural urban bottleneck 2-way migration
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../rural_urban_bottle_2way.est ../rural_urban_bottle_2way.tpl ../rural_urban_bottle_2way_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile rural_urban_bottle_2way.tpl --estfile rural_urban_bottle_2way.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_rur_urb_bottle_2way.txt

## urban bottleneck 2-way migration
for i in $(seq 1 100)
do
echo "mkdir run$i; cd run$i; cp ../urban_bottle_2way.est ../urban_bottle_2way.tpl ../urban_bottle_2way_jointMAFpop1_0.obs .; installed_software/fsc28_linux64/fsc28 --tplfile urban_bottle_2way.tpl --estfile urban_bottle_2way.est --removeZeroSFS --numsims 200000 --numloops 50 --msfs --minSFSCount 1 --dnatosnp 0 --allsites --maxlhood --seed $RANDOM --cores 4"
done>fsc_urb_bottle_2way.txt

```

Use custom scripts from https://speciationgenomics.github.io/fastsimcoal2/ to determine best run and model selection using AIC
