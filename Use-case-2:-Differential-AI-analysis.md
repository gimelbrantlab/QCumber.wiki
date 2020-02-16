> The markdown for this use case is available via [this link](https://github.com/gimelbrantlab/QCumber/wiki/markdowns/QCumber_Manual_UseCase2_DifferentialAI.Rmd).

Prepare the environment...

``` r 
library("QCumber")
library("tidyverse")

# To install QCumber:
# devtools::install_github("gimelbrantlab/QCumber")
```

...including data files with allelic counts

``` bash 
for FILE in UNTREATED_processed_gene.v3.1.txt TREATED_processed_gene.v3.1.txt
do
  wget -nc https://github.com/gimelbrantlab/QCumber/wiki/data/$FILE
done
```

***

## Data

For the walk-through, we are using a small example dataset, comparing AI in mouse lymphocytes before and after treatment with DNMT inhibitor [from Gupta et al]. Lymphocytes are from a female mouse with high SNP density, an F1 cross between B6 and Cast strains. We analyze just a few chromosomes. Note that full-scale data would take longer to process, depending on the size.

### Experiment design

We have 2 samples, control cells and cells treated with 10µM 5-aza-dC.

| #       | experiment          | number of repicates |
|---------|---------------------|---------------------|
| 1       | Control             | 2                   |
| 2       | Treated             | 2                   |
 
Design matrix describes the experiment, enabling convenient access to input parameters for _QCumber_ functions.

``` r
experimentNames <- c("Control", "Treated")
techReps <- c(2, 2)
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps)
```

### Load the data

Load tables of allelic counts into a dataframe. 

``` r
# (!) If you've used the cell above to download the example data files, they are in the working directory. Change as needed for your data.  
D <- getwd()
CTRL <- "UNTREATED_processed_gene.v3.1.txt"
TRTM <- "TREATED_processed_gene.v3.1.txt"

inTables <- file.path(D, c(CTRL,TRTM))
geneCountTab <- GetGatkPipelineTabs(inFiles = inTables, nReps = designMatrix$techReps, contigs = 1:19)
# (!) Note that we have filtered for mouse autosomes (contigs = 1:19)
```

***

# Differential AI analysis

Calculate allelic imbalances for all genes, pooling technical replicates. 
To exclude genes with very low coverage, we use threshold of 10 counts.

``` r
aiTable = Reduce(function(x,y){merge(x, y, by="ID")},
  lapply(1:length(designMatrix$techReps), function(i){
    CountsToAI(df = geneCountTab, reps = unlist(designMatrix$replicateNums[i]), thr=10)
  })
)
colnames(aiTable) <- c("ID", paste("Gene AI -", designMatrix$experimentNames))
```

And visualize AI correlations:

``` r
gg_AI <- ggplot(na.omit(aiTable), 
                aes_string(x = as.name(paste("Gene AI -", designMatrix$experimentNames[1])), 
                           y = as.name(paste("Gene AI -", designMatrix$experimentNames[2])))) +
           geom_point(size=0.5) +
           theme_bw() +
           coord_fixed() 
gg_AI
```
![pic1](https://github.com/gimelbrantlab/QCumber/wiki/img/ucase2_ai.png)


Calculate QCC-corrected confidence intervals (CI) for AI values for all genes. 
To exclude genes with very low coverage, we use threshold of 10 counts.

``` r
diffAI <- PerformBinTestAIAnalysisForTwoConditions(geneCountTab, 
                                                   vect1CondReps = designMatrix$replicateNums[[1]], 
                                                   vect2CondReps = designMatrix$replicateNums[[2]], 
                                                   thr=10)

head(diffAI$Output, n = 5) # first rows
```

List genes that do show differential allelic imbalance between two conditions, based on the QCC-corrected proportional test (95%, MHT corrected). _NA_ mask is applied if the gene didn't pass the threshold.

``` r
diffAI$Output[!is.na(diffAI$Output$BT_CC) & diffAI$Output$BT_CC == T, ]
```
Columns:

**sumCOV_1** and **matCOV_1** : total allelic counts and "maternal" counts (for first allele) for sample 1

**AI_1** : point AI estimate for sample 1 (AI=matCOV/sumCOV)

**BT_CIleft_1** and **BT_CIright_1** : 95% CI boundaries for binomial test (Bonferroni-corrected)

**BT_CIleft_CC_1** and **BT_CIright_CC_1** : 95% CI boundaries for QCC-corrected proportional test 

*...same fields for sample 2...*

**BT_pval** and **BT** : test decision for binomial test

**BT_pval_CC** and **BT_CC** : test decision for QCC-corrected test


> Note: With precomputed QCC values for each sample, they may be used in function `PerformBinTestAIAnalysisForTwoConditions_knownCC` that skips procedure of fitting QCC and thus works faster.

Now we may add computed QCC (mean of QCCs for each experiment, in case of >2 replicates) to design matrix:

``` r
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps, 
                            corrConst = sapply(diffAI$CC, function(cc){mean(cc)}))
```


Compare number of genes with differential AI before and after QCC correction:

```{r}
paste("Before QCC correction:", nrow(diffAI$Output[!is.na(diffAI$Output$BT) & diffAI$Output$BT == T, ]))
paste("After QCC correction:", nrow(diffAI$Output[!is.na(diffAI$Output$BT_CC) & diffAI$Output$BT_CC == T, ]))
```

2/3 results in the uncorrected test appear to be false positives. Let us visualise this difference:

``` r
ggplot(na.omit(diffAI$Output), aes(AI_1, AI_2)) +
  geom_point(aes(fill=(sumCOV_1+sumCOV_2)/2, color=BT_CC, size=BT), shape=21) +
  scale_fill_gradient(low="lightgray", high="black", trans = "log2",
                       breaks = c(50, 500, 5000),
                       labels = c(50, 500, 5000)) +
  scale_color_manual(values = c('black', 'red')) +
  theme_bw() +
  labs(x = paste("Gene AI -", designMatrix$experimentNames[1]), 
       y = paste("Gene AI -", designMatrix$experimentNames[2]), 
       color = "differential \n(QCC corrected test)", 
       size = "differential \n(binomial test)", 
       fill = "Mean Allelic Counts") +
  theme(legend.key = element_blank(), legend.background=element_blank(),
        legend.position="right") +
  coord_fixed()
```
![pic2](https://github.com/gimelbrantlab/QCumber/wiki/img/ucase2_diff.png)