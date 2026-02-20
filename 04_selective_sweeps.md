## 4 - Signatures of selective sweeps

To identify selective sweeps within outlier regions of interest in both habitat and morph comparisons we used ancestral recombination graphs (ARG).

ARGweaver is applied to a set of blocks per chromosome. We broke up each chromosome into blocks of 2Mb with 100kb overlap according to Hejase et al. 2020.

```
OUT=chr1_all # output location
ARG=/home/mpb63/installed_software/argweaver/bin # path to ARGweaver software
n=1

# Input (example given for chr1)
# vcf file - 1_maf05_rehead.vcf.gz
# regions list with all the blocks per chromosome - regions_list/regions_chr1


# using the regions list make the file with all ARG blocks in array
while read r; do
  echo "module load miniconda; conda activate /home/mpb63/project/conda_env/argweaver; $ARG/arg-sample --vcf 1_maf05_rehead.vcf.gz --region $r --mask-uncertain 0.8 --popsize 1000000 -r 1e-9 --ntimes 20 --maxtime 1e7 --delta 0.005 --randomize-phase 1.0 --unphased --sample-phase 10 -n 1000 -o $OUT/argblock_${n}_chr1"
  n=$((n+1))
done <regions_list/regions_chr1 > argweaver_chr$1_blocks_all.txt


```

Following this we used the code from the paper "Genomic islands of differentiation in a rapid avian radiation have been driven by recent selective sweeps" by Hussein A. Hejase, Ayelet Salman-Minkov, Leonardo Campagna, Melissa J. Hubisz, Irby J. Lovette, Ilan Gronau, and Adam Siepel (2020)

Code can be found at: https://github.com/CshlSiepelLab/bird_capuchino_analysis/tree/master/ARG_analysis