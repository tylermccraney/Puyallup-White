Ancestry Model for Classifying White River Spring Chinook Salmon
================
Tyler McCraney, Northwest Indian Fisheries Commission

### White River Spring (WRS) Chinook Salmon

Lets follow up on the mixed-ancestry model with some additional analysis
to evaluate the model fit. The method we apply was published by Genís
Garcia-Erill and Anders Albrechtsen
([2020](https://onlinelibrary.wiley.com/doi/abs/10.1111/1755-0998.13171)).
The app they developed, **evalAdmix**, checks for model
violations—including ghost admixture and population bottlenecks—by
comparing empirical genotypes against those predicted by the
mixed-ancestry model (i.e., ancestral genotype estimates in
`gdatw3.2.P`).

We pass the ADMIXTURE outputs with the mixed-ancestry classifications to
evalAdmix.

``` r
library(tidyverse)

tibl2 <- 
  readRDS("../data/tibl2.rds")

par(mar=c(7, 4, 4, 2) + 0.1)
barplot(t(as.matrix(tibl2[2:3])), col=hcl.colors(3)[-2], ylab="Ancestry", border=NA, names.arg=tibl2$Q, las=2, cex.names=0.4, space=0, main=expression(italic(K)==2*`*`), font.main=1)
abline(v=c(226, 968, 1005, 1064), col="white")
mtext(text="Baseline Spring", adj=0.08)
mtext(text="'Spring'")
mtext(text="?", adj=0.73)
mtext(text="'Fall'", adj=0.77)
mtext(text="Baseline Fall", adj=0.90)
```

![](ancestry-models4_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

``` r
tibl2c <- filter(tibl2, !is.na(V1))
```

``` zsh
cd ~/Library/CloudStorage/GoogleDrive-tmccraney@nwifc.org/My Drive/Puyallup-White/admixture

/Users/tylermccraney/evalAdmix/evalAdmix -plink gdatw3 -fname gdatw3.2.P -qname gdatw3.2.Q -method corrected -P 9 -o gdatw3.2.txt
```

    ## zsh:cd:1: no such file or directory: Drive/Puyallup-White/admixture Drive/Puyallup-White/Puyallup-White
    ## WARNING: -method corrected does not use multithreading; running single-threaded regardless of -P 9.
    ## NOTE: -minMaf / -minLrt / -minInd are beagle/NGSadmix-em filters and have no effect with -method corrected on -plink input.
    ## can't open:gdatw3.2.Q
    ## evalAdmix version 1.0
    ## /Users/tylermccraney/evalAdmix/evalAdmix -plink gdatw3 -fname gdatw3.2.P -qname gdatw3.2.Q -method corrected -P 9 -o gdatw3.2.txt

``` r
source("~/evalAdmix/visFuns.R")

pop <- as.character(filter(tibl2, !is.na(Q))$Q) # N length character vector with each individual population assignment

names(pop) <- filter(tibl2, !is.na(Q))$ID

q <- as.matrix(read.table("~/Library/CloudStorage/GoogleDrive-tmccraney@nwifc.org/My Drive/Puyallup-White/admixture/gdatw3.2.Q")) # admixture porpotions q is optional for visualization but if used for ordering plot might look better
rownames(q) <- filter(tibl2, !is.na(Q))$ID
r <- as.matrix(read.table("~/Library/CloudStorage/GoogleDrive-tmccraney@nwifc.org/My Drive/Puyallup-White/admixture/gdatw3.2.txt"))

ord <- orderInds(pop=pop, q=q) # ord is optional but this make it easy that admixture and correlation of residuals plots will have individuals in same order

par(mar=c(5, 4, 4, 2) + 0.1)

plotAdmix(q=q, pop=pop, ord=ord)
```

![](ancestry-models4_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
plotCorRes(cor_mat=r, pop=pop, ord=ord, title="Admixture evaluation as correlation of residuals", max_z=0.25, min_z=-0.25)
```

![](ancestry-models4_files/figure-gfm/unnamed-chunk-3-2.png)<!-- -->

- Strong Positive Correlations Within “Fall” and “Hybrid” (Dark Red
  Blocks on the Diagonal): The bottom-right squares for Hybrid and Fall
  are solid dark red (≈ +0.20 to +0.25). Fish within these groups share
  substantial genetic similarity that the K=2 model fails to
  explain—typically a sign of unmodeled substructure (e.g., distinct
  sub-populations or tributaries lumped together) or recent
  bottlenecks/drift within the Fall/Hybrid lineages.

- Strong Negative Correlations Between “Spring” and “Fall/Hybrid” (Dark
  Blue Off-Diagonal Bands): The upper-left region comparing Spring
  against Hybrid and Fall is heavily saturated in dark blue (≈ -0.25).
  Because K=2 forces all fish onto a single two-source axis, individuals
  with different evolutionary histories are artificially forced to share
  ancestral components, producing opposite residual errors.

- Heterogeneity Within “Spring”: In the individual-level triangle (left
  side), the Spring group shows a mix of red and blue cross-hatching
  rather than a uniform grey wash. This aligns with the admixture
  barplot showing a wide gradient across Spring fish, suggesting
  internal structure or varying degrees of introgression rather than a
  single homogeneous baseline.
