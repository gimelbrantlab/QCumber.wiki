> The markdown for this use case is available via [this link](https://github.com/gimelbrantlab/QCumber/wiki/markdowns/QCumber_Manual_UseCase2_DifferentialAI.Rmd).

Before we start, please, install QCumber:
```{r}
devtools::install_github("gimelbrantlab/QCumber")
```

Also download tables needed for this worked example:

```{bash}
wget https://github.com/gimelbrantlab/QCumber/wiki/data/Abl1_5M_processed_gene.v3.1.txt
wget https://github.com/gimelbrantlab/QCumber/wiki/data/Abl2_5M_processed_gene.v3.1.txt
```

***

```{r}
library("QCumber")
library("tidyverse")
```

## Data

To demonstrate how the pipeline works, we are going to use sampled data from drug treatment experiment.

### Experiment design

The first step is to create design matrix describing the experiment, it would be convenient to use it.

In our example we have 2 samples, control data and treated with 10$\mu$M 5-aza-dC (we call them further untreated and 5-aza-dC treated respectivelly).


| #       | experiment                    | number of repicates |
|---------|-------------------------------|---------------------|
| 1       | DMSO                          | 2                   |
| 2       | Treatment 5-aza-dC (10$\mu$M) | 2                   |


```{r}
experimentNames <- c("Untreated", "5-aza-dC treated")
techReps <- c(2, 2)
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps)

designMatrix
```

### Load the data

Use **GetGatkPipelineTabs** function to load the two given allelic counts tables into _geneCountTab_, dataframe with counts for all genes, for all replicates and conditions in the current analysis. 

We're going to work with autosomal genes, and in our tables chromosomes are decoded "1","2",...,"X", thus we filter for `1:19` (mice autosomes). 

> If we would have, for example, notation "chr1","chr2",...,"chrX", we should've filter accordingly for the present names, `paste0('chr',1:19)`.

```{r}
# (!) Insert here the real path to the directory with loaded allelic counts tables: 
# D <- "/"

inTables <- paste0(D, c("UNTREATED_processed_gene.v3.1.txt", "TREATED_processed_gene.v3.1.txt"))
geneCountTab <- GetGatkPipelineTabs(inFiles = inTables, nReps = designMatrix$techReps, contigs = 1:19)

head(geneCountTab, n = 10) # first rows
```

## Differential AI analysis

We define a gene as demonstrating differential allelic imbalance in two conditions if the null hypothesis of being the same was rejected using QCC-corrected binomial test.

Perform differential analysis comparing AI estimates in two conditions (95%, corrected on multiple testing) and test statistics using the function below:

```{r}
diffAI <- PerformBinTestAIAnalysisForTwoConditions(geneCountTab, vect1CondReps = 1:2, vect2CondReps = 3:4, thr=10)

diffAI$Output
```

And have a look at the genes that shown differential AI:

```{r}
diffAI$Output[!is.na(diffAI$Output$BT_CC) & diffAI$Output$BT_CC == T, ]
```

> With precomputed QCCs for each sample, they may be used in function `PerformBinTestAIAnalysisForTwoConditions_knownCC` that skips procedure of fitting QCC and thus works faster.

Now we may add computed QCC (mean of QCCs for each experiment, in case of >2 replicates) to design matrix:

```{r}
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps, 
                            corrConst = sapply(diffAI$CC, function(cc){mean(cc)}))
designMatrix
```

The table contains both results of QCC-corrected test and test before correction.
Now we may compare the number of called genes with differential AI:


```{r}
paste("Before QCC correction:", nrow(diffAI$Output[!is.na(diffAI$Output$BT) & diffAI$Output$BT == T, ]))
paste("Before QCC correction:", nrow(diffAI$Output[!is.na(diffAI$Output$BT_CC) & diffAI$Output$BT_CC == T, ]))
```

2/3 results appear to be false positives for the uncorrected test. Let us visualise this difference:

```{r}
ggplot(na.omit(diffAI$Output), aes(AI_1, AI_2)) +
  geom_point(aes(fill=(sumCOV_1+sumCOV_2)/2, color=BT_CC, size=BT), shape=21) +
  scale_fill_gradient(low="lightgray", high="black", trans = "log2",
                       breaks = c(50, 500, 5000),
                       labels = c(50, 500, 5000)) +
  scale_color_manual(values = c('black', 'red')) +
  theme_bw() +
  labs(x = "Gene AI - Replicate 1", y = "Gene AI - Replicate 2", 
       color = "differential \n(QCC corrected test)", size = "differential \n(binomial test)", fill = "Allelic Counts") +
  theme(legend.key = element_blank(), legend.background=element_blank(),
        legend.position="right") +
  coord_fixed()
```