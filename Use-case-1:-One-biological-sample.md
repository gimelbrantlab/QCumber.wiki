> The markdown for this use case is available via [this link](https://github.com/gimelbrantlab/QCumber/wiki/markdowns/QCumber_Manual_UseCase1_OneSample.Rmd).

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

We start by loading QCumber library:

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

## Glance over the data

Let's glance over the data first. 

We can calculate mean alellic coverages and allelic imbalances for all genes for all experimental conditions pooling technical replicates. For gene coverage we will use a considerable threshold 10 to skip considering undercovered genes:

```{r}
aiTable = Reduce(function(x,y){merge(x, y, by="ID")},
  lapply(1:length(designMatrix$techReps), function(i){
    CountsToAI(df = geneCountTab, reps = unlist(designMatrix$replicateNums[i]), thr=10)
  })
)
colnames(aiTable) <- c("ID", designMatrix$experimentNames)

head(na.omit(aiTable), n = 10) # first rows
```

Let's visualize AI correlations:

```{r, fig.height=4, fig.width=4}
gg_AI <- ggplot(na.omit(aiTable), 
                aes_string(x = as.name(designMatrix$experimentNames[1]), 
                           y = as.name(designMatrix$experimentNames[2]))) +
           geom_point(size=0.5) +
           theme_bw() +
           coord_fixed() 
gg_AI
```

## One sample analysis

Let's calculate AI confidence intervals for each gene in our samples. 
We will construct 95%-CIs around AIs and get the resulting classification finding the genes demonstrating statistical difference with 50:50.

First, we need to get QCC for the experiments:

### QCC calculation

The less exponential base `EPS` (default=1.05) for coverage binning, the greater the threshold for the number `binNObs` (default=40) of genes per bin to be included in fitting analysis, and the more bins involved in the analysis, the more accurate are the expecting results. This defaults are recommended to be changed only in the case when it is not sufficient number and coverage density of genes in the analysis. 

```{r}
QCCs <- lapply(1:length(designMatrix$techReps), function(i){
   resCC <- ComputeCorrConstantsForAllPairsReps(inDF = geneCountTab,
                                                vectReps = unlist(designMatrix$replicateNums[i]),
                                                EPS = 1.05, thr = 10)
   sapply(resCC, function(x){x$fittedCC})
 })
```

> You may use `QCCs = list(1.4, 1.2)` if you want to skip previous step.

Now we may add computed QCC (mean of QCCs for each experiment, in case of >2 replicates) to design matrix:

```{r}
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps, 
                            corrConst = sapply(QCCs, function(cc){mean(cc)}))
designMatrix
```

### CI(AI) calculation

We define a gene as demonstrating allelic imbalance if the null hypothesis of being 50:50 was rejected using QCC-corrected binomial test.

Having precomputed QCC for each of the experiments, we may calculate tables with AI confidence intervals (95%, corrected on multiple testing) and test statistics using the function below:

```{r}
AICI_tables <- lapply(1:length(designMatrix$techReps), function(i){
  PerformBinTestAIAnalysisForConditionNPoint_knownCC(inDF = geneCountTab, vectReps = designMatrix$replicateNums[i], 
                                                     vectRepsCombsCC = designMatrix$corrConst[i], thr = 10)
})
head(AICI_tables[[1]], n = 10)
head(AICI_tables[[2]], n = 10)
```

> Alternativelly, we may perform both steps (QCC calculation and CI(AI) table creation) using function `PerformBinTestAIAnalysisForConditionNPoint`.

The table contains both results of QCC-corrected test and test before correction.
Now we may compare test results before and after QCC correction. First let's compare number of genes considered signifficantly different from 50:50 according to uncorrected and QCC-corrected tests.

For untreated data:

```{r}
paste("Before QCC correction:", nrow(AICI_tables[[1]][!is.na(AICI_tables[[1]]$BT) & AICI_tables[[1]]$BT == T, ]))
paste("Before QCC correction:", nrow(AICI_tables[[1]][!is.na(AICI_tables[[1]]$BT_CC) & AICI_tables[[1]]$BT_CC == T, ]))
```

For 5aza-dC treated data:

```{r}
paste("Before QCC correction:", nrow(AICI_tables[[2]][!is.na(AICI_tables[[2]]$BT) & AICI_tables[[2]]$BT == T, ]))
paste("Before QCC correction:", nrow(AICI_tables[[2]][!is.na(AICI_tables[[2]]$BT_CC) & AICI_tables[[2]]$BT_CC == T, ]))
```

Then let's make a clear visualisation:

```{r}
gg_test <- lapply(1:length(designMatrix$experimentNames), function(i){
  cowplot::plot_grid(
    ggplot(na.omit(AICI_tables[[i]]), aes(sumCOV, AI, col=BT, alpha=BT)) +
      geom_point(size=0.5) +
      scale_color_manual(values=c("grey","red")) +
      scale_alpha_manual(values=c(0.1, 1)) +
      theme_bw() +
      scale_x_log10() +
      xlab("Total allelic count") + 
      ggtitle("Before correction", subtitle = "biased genes") +
      theme(legend.position = "none", 
            plot.title = element_text(hjust = 0.5), 
            plot.subtitle = element_text(hjust = 0.5, colour = 'red')),
    ggplot(na.omit(AICI_tables[[i]]), aes(sumCOV, AI, col=BT_CC, alpha=BT)) +
      geom_point(size=0.5) +
      scale_color_manual(values=c("grey","red")) +
      scale_alpha_manual(values=c(0.1, 1)) +
      theme_bw() +
      scale_x_log10() +
      xlab("Total allelic count") + 
      ggtitle(paste0("QCC (", round(designMatrix$corrConst[i],2),") corrected test"), subtitle = "biased genes") +
      theme(legend.position = "none", 
            plot.title = element_text(hjust = 0.5), 
            plot.subtitle = element_text(hjust = 0.5, colour = 'red'))
  )
})
```

For greater QCC the difference between results of uncorrected and QCC-corrected test becomes more visible. For untreated data:

```{r}
gg_test[[1]]
```

For 5aza-dC treated data:

```{r}
gg_test[[2]]
```