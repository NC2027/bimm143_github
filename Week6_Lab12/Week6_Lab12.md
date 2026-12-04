# Week6_Lab12_RNA Seq Analysis with DESeq2
Nancy

- [1. BioConductor Setup](#1-bioconductor-setup)
- [2. Background](#2-background)
- [3. Import countData and colData](#3-import-countdata-and-coldata)
- [Analysis](#analysis)
  - [Our Plan](#our-plan)
- [DESeq2 Analysis](#deseq2-analysis)
- [Summary Figure](#summary-figure)
- [Save our results so far](#save-our-results-so-far)
- [Adding Annotation](#adding-annotation)
- [Pathway Analysis](#pathway-analysis)

## 1. BioConductor Setup

We just installed the package, `DESeq2`. Next, type `library(DESeq2)` in
the console. No error message means it was successfully downloaded. -
some base R functions will be replaced by DESeq2 functions

## 2. Background

Today we will do our first RNASeq analysis of a distant dataset from a
study of a common synthetic glucacorticoid, called dexamethasome, on
airway smooth muscle cells.

## 3. Import countData and colData

There are two input CSV files to read, the first is so-called “counts”
data and the 2nd is metadata about the design of the experiment
(i.e. the columns in “counts”).

``` r
# Load the data
counts <- read.csv("airway_scaledcounts.csv", row.names=1)
metadata <-  read.csv("airway_metadata.csv")
```

Let’s check our two datasets. The counts dataset contains observations
representing individual genes from the ENSEMBL site.

``` r
head(counts)
```

                    SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516
    ENSG00000000003        723        486        904        445       1170
    ENSG00000000005          0          0          0          0          0
    ENSG00000000419        467        523        616        371        582
    ENSG00000000457        347        258        364        237        318
    ENSG00000000460         96         81         73         66        118
    ENSG00000000938          0          0          1          0          2
                    SRR1039517 SRR1039520 SRR1039521
    ENSG00000000003       1097        806        604
    ENSG00000000005          0          0          0
    ENSG00000000419        781        417        509
    ENSG00000000457        447        330        324
    ENSG00000000460         94        102         74
    ENSG00000000938          0          0          0

``` r
head(metadata)
```

              id     dex celltype     geo_id
    1 SRR1039508 control   N61311 GSM1275862
    2 SRR1039509 treated   N61311 GSM1275863
    3 SRR1039512 control  N052611 GSM1275866
    4 SRR1039513 treated  N052611 GSM1275867
    5 SRR1039516 control  N080611 GSM1275870
    6 SRR1039517 treated  N080611 GSM1275871

> **Q1.** How many genes are in this dataset?

``` r
nrow(counts)
```

    [1] 38694

The `metadata` rows correspond to `counts` columns. Each one represents
a pairing of a cell line and treatment condition (control or treated).

``` r
head(metadata)
```

              id     dex celltype     geo_id
    1 SRR1039508 control   N61311 GSM1275862
    2 SRR1039509 treated   N61311 GSM1275863
    3 SRR1039512 control  N052611 GSM1275866
    4 SRR1039513 treated  N052611 GSM1275867
    5 SRR1039516 control  N080611 GSM1275870
    6 SRR1039517 treated  N080611 GSM1275871

> **Q2.** How many ‘control’ cell lines do we have?

We have 4 control cell lines.

``` r
sum(metadata[, "dex"] == "control")
```

    [1] 4

``` r
table(metadata$dex)
```


    control treated 
          4       4 

## Analysis

### Our Plan

We want to compare control vs treated. There are multiple replicates of
control vs treated to have higher confidence in our answers. We can
calculate the mean count value for every gene (i.e. rows) in all 4
“control” expriments and compare it to the mean “count” value in all
“treated” experiments (i.e. columns).

1.  Extract all “control” columns
2.  Calculate the mean for each row (gene) of these columns
3.  Do the same for “treated” to get a `treated.mean`

The `dex` column in `metadata` tells us which cell lines are control

``` r
# save the control columns as indices
control.inds <- metadata$dex == "control"
```

``` r
control.counts <- counts[, control.inds]

# Check that we've extracted only the control columns for all genes, so row# = 38694 and col# = 4
dim(control.counts)
```

    [1] 38694     4

To double check we extracted the correct columns, head the extracted
data:

``` r
head(control.counts)
```

                    SRR1039508 SRR1039512 SRR1039516 SRR1039520
    ENSG00000000003        723        904       1170        806
    ENSG00000000005          0          0          0          0
    ENSG00000000419        467        616        582        417
    ENSG00000000457        347        364        318        330
    ENSG00000000460         96         73        118        102
    ENSG00000000938          0          1          2          0

Now, calculate the mean expression of each gene for all control cell
lines (i.e. ).

> **Q3** How would you make the above code in either approach more
> robust? Is there a function that could help here?

``` r
control.mean <- rowMeans(control.counts)
```

Now, find the mean gene expression in all treated groups:

> **Q4** Follow the same procedure for the treated samples
> (i.e. calculate the mean per gene across drug treated samples and
> assign to a labeled vector called treated.mean)

``` r
# Establish indices for treated group
treated.inds <- metadata$dex == "treated"

# Extract all columns that are "treated"
treated.counts <- counts[, treated.inds]

# Calculated the mean gene expression for each gene for all "treated" cell lines
treated.mean <- rowMeans(treated.counts)
```

You can also write this in one line instead:

``` r
treated.mean_2 <- rowMeans(counts[, metadata$dex == "treated"])
```

For easy book-keeping lets store these two mean values together in one
dataframe called `meancounts`

``` r
# creates a dataframe from control and treated mean values
meancounts <- data.frame(control.mean, treated.mean)
```

> **Q5** Make a plot with base R or ggplot2

``` r
# Using Base R
plot(meancounts)
```

![](Week6_Lab12_files/figure-commonmark/unnamed-chunk-13-1.png)

``` r
# Using ggplot2
library(ggplot2)

ggplot(meancounts) + 
  aes(control.mean, treated.mean) + 
  geom_point(alpha = 0.2)
```

![](Week6_Lab12_files/figure-commonmark/unnamed-chunk-13-2.png)

> **Q6.** Try plotting both axes on a log scale. What is the argument to
> plot() that allows you to do this?

Most of our data is overlapping in the lower x-axis end, so we can
replot with our data transformed on a log scale to view all of our
genes.

``` r
ggplot(meancounts) + 
  aes(control.mean, treated.mean) + 
  geom_point(alpha = 0.2) + 
  scale_x_log10() + 
  scale_y_log10()
```

    Warning in scale_x_log10(): log-10 transformation introduced infinite values.

    Warning in scale_y_log10(): log-10 transformation introduced infinite values.

![](Week6_Lab12_files/figure-commonmark/unnamed-chunk-14-1.png)

We can compare the mean values of treated and control in terms of “log
fold change values”. Typically, we use log2 units:

``` r
20/40
```

    [1] 0.5

``` r
# No change when control and treated have the same gene expression level
log2(20/20) # no change = 0
```

    [1] 0

``` r
# Upregulation in gene expression
log2(40/20) # change = 1
```

    [1] 1

``` r
# Downregulation
log2(20/40) # change = -1
```

    [1] -1

Let’s add our Log 2 Fold Change `log2fc` values to our `meancounts` data
frame.

``` r
meancounts$log2fc <- log2(meancounts$treated.mean / meancounts$control.mean)
```

``` r
head(meancounts)
```

                    control.mean treated.mean      log2fc
    ENSG00000000003       900.75       658.00 -0.45303916
    ENSG00000000005         0.00         0.00         NaN
    ENSG00000000419       520.50       546.00  0.06900279
    ENSG00000000457       339.75       316.50 -0.10226805
    ENSG00000000460        97.25        78.75 -0.30441833
    ENSG00000000938         0.75         0.00        -Inf

A common threshold for calling a gene “upregulated” is a log2fc value of
+2 (i.e. 4 times more). For “downregulated”, it is -2 (i.e. 4 times
less).

First, filter out zero-count genes, as we can’t say anything about them
if we don’t have any count data for them.

``` r
zero.vals <- which(meancounts[,1:2]==0, arr.ind=TRUE)

to.rm <- unique(zero.vals[,1])
mycounts <- meancounts[-to.rm,]
head(mycounts)
```

                    control.mean treated.mean      log2fc
    ENSG00000000003       900.75       658.00 -0.45303916
    ENSG00000000419       520.50       546.00  0.06900279
    ENSG00000000457       339.75       316.50 -0.10226805
    ENSG00000000460        97.25        78.75 -0.30441833
    ENSG00000000971      5219.00      6687.50  0.35769358
    ENSG00000001036      2327.00      1785.75 -0.38194109

> **Q7.** What is the purpose of the arr.ind argument in the which()
> function call above? Why would we then take the first column of the
> output and need to call the unique() function?

- arr.ind argument returns the row and column indices of genes with zero
  values, so we take the first column of the output because that gives
  us the row index to remove (aka the gene).
- Calling unique() will prevent double counting as the goal is to remove
  any gene (row) with a zero value, but for a gene that has zero values
  in both treated and control columns, its row index will show up twice,
  so we’ll want to prevent removing that same gene twice.

> **Q8.** Using the up.ind vector above can you determine how many up
> regulated genes we have at the greater than 2 fc level?

``` r
up.ind <- mycounts$log2fc > 2
sum(up.ind)
```

    [1] 250

> **Class Q** How many genes are upregulated at +2 or above?

``` r
sum(mycounts$log2fc >= 2)
```

    [1] 314

## DESeq2 Analysis

Let’s do this properly and put a p-value on these differences to keep
our inner stats nerd happy!

``` r
library(DESeq2)
```

To use DESeq2, we need to have our input data (our `counts` and
`metadata`) stored together in a specidic format that DESeq uses.

``` r
## setup for DESeq
dds <- DESeqDataSetFromMatrix(countData = counts, 
                              colData = metadata, 
                              design = ~dex)
```

    converting counts to integer mode

    Warning in DESeqDataSet(se, design = design, ignoreRank): some variables in
    design formula are characters, converting to factors

Now we can run the main analysis with the `DESeq()` function

``` r
dds <- DESeq(dds)
```

    estimating size factors

    estimating dispersions

    gene-wise dispersion estimates

    mean-dispersion relationship

    final dispersion estimates

    fitting model and testing

We can get our main results table from this `dds` object with the
`results()` function:

``` r
res <- results(dds)
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 6 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj
                    <numeric>
    ENSG00000000003  0.163017
    ENSG00000000005        NA
    ENSG00000000419  0.175937
    ENSG00000000457  0.961682
    ENSG00000000460  0.815805
    ENSG00000000938        NA

Multiple testing problem in high-throughput biology: the more times you
test, the more false positives you can get. Many iterations of asking
(e.g. more you torture the data, more it confesses). P-adjust adds a
correction to account for multiple-testing. Values are scaled to prevent
being mislead by multiple testing.

## Summary Figure

A common plot in this type of work combines log2fc values and adjusted
p-values together into one figure to highlight genes to focus on that
both change a lot in expression values and that change is significant.
Some folks call this a volcano plot.

``` r
ggplot(res) + 
  aes(log2FoldChange, padj) + 
  geom_point()
```

    Warning: Removed 23549 rows containing missing values or values outside the scale range
    (`geom_point()`).

![](Week6_Lab12_files/figure-commonmark/unnamed-chunk-25-1.png)

``` r
ggplot(res) + 
  aes(log2FoldChange, -log(padj)) + 
  geom_point() +
  geom_vline(xintercept = -2, col= "red") + 
  geom_vline(xintercept = + 2, col= "red") + 
  geom_hline(yintercept = -log(0.05), col = "red")
```

    Warning: Removed 23549 rows containing missing values or values outside the scale range
    (`geom_point()`).

![](Week6_Lab12_files/figure-commonmark/unnamed-chunk-26-1.png)

Add colour to our volcano plot to more clearly highlight the subset of
genes that we will take forward next day to furhter analysis.

``` r
color_all <- rep("gray", nrow(res))
color_all[abs(res$log2FoldChange) > 2] <- "red"

inds <- (res$padj < 0.01) & (abs(res$log2FoldChange) > 2)
color_all[inds] <- "blue"

ggplot(res) +
  aes(log2FoldChange, -log(padj)) +
  geom_point(col = color_all) +
  geom_vline(xintercept = -2, col= "red") + 
  geom_vline(xintercept = + 2, col= "red") + 
  geom_hline(yintercept = -log(0.05), col = "red")
```

    Warning: Removed 23549 rows containing missing values or values outside the scale range
    (`geom_point()`).

![](Week6_Lab12_files/figure-commonmark/unnamed-chunk-27-1.png)

## Save our results so far

``` r
write.csv(res, file = "my_results.csv")
```

## Adding Annotation

Our main results to date are in the object called `res`. It has only
ENSEMBLE IDs at the minute `rownames(res)`

``` r
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 6 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj
                    <numeric>
    ENSG00000000003  0.163017
    ENSG00000000005        NA
    ENSG00000000419  0.175937
    ENSG00000000457  0.961682
    ENSG00000000460  0.815805
    ENSG00000000938        NA

We will use two bioconductor packages to add gene symbols and entrez IDs
to our results. These are **AnnotationDbi** and **org.Hs.eg.db**

To install these, we need to use BiocManager `BiocManager::install()`

``` r
library(AnnotationDbi)
library(org.Hs.eg.db)
```

Let’s first have a peak at the different database fromats we can “map”
between:

``` r
columns(org.Hs.eg.db)
```

     [1] "ACCNUM"       "ALIAS"        "ENSEMBL"      "ENSEMBLPROT"  "ENSEMBLTRANS"
     [6] "ENTREZID"     "ENZYME"       "EVIDENCE"     "EVIDENCEALL"  "GENENAME"    
    [11] "GENETYPE"     "GO"           "GOALL"        "IPI"          "MAP"         
    [16] "OMIM"         "ONTOLOGY"     "ONTOLOGYALL"  "PATH"         "PFAM"        
    [21] "PMID"         "PROSITE"      "REFSEQ"       "SYMBOL"       "UCSCKG"      
    [26] "UNIPROT"     

We can use the `mapIds()` function to translate or map our “ENSEMBL”
format rownames to gene “SYMBOL” etc.

``` r
res$symbol <- mapIds(org.Hs.eg.db, 
              keys=rownames(res), # Our current IDs
              keytype= "ENSEMBL", # Their current format
              column= "SYMBOL") # The format we want! 
```

    'select()' returned 1:many mapping between keys and columns

``` r
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 7 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj      symbol
                    <numeric> <character>
    ENSG00000000003  0.163017      TSPAN6
    ENSG00000000005        NA        TNMD
    ENSG00000000419  0.175937        DPM1
    ENSG00000000457  0.961682       SCYL3
    ENSG00000000460  0.815805       FIRRM
    ENSG00000000938        NA         FGR

We can also add “GENENAME” and “ENTREZID”, can you add these in the same
way resulting in a `res$genename` and `res$entrez` columns in our main
`res` results object:

``` r
res$genename <- mapIds(org.Hs.eg.db, 
                keys=rownames(res), # Our current IDs
                keytype= "ENSEMBL", # Their current format
                column= "GENENAME") # The format we want! 
```

    'select()' returned 1:many mapping between keys and columns

``` r
res$entrez <- mapIds(org.Hs.eg.db, 
              keys=rownames(res), # Our current IDs
              keytype= "ENSEMBL", # Their current format
              column= "ENTREZID") # The format we want! 
```

    'select()' returned 1:many mapping between keys and columns

``` r
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 9 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj      symbol               genename      entrez
                    <numeric> <character>            <character> <character>
    ENSG00000000003  0.163017      TSPAN6          tetraspanin 6        7105
    ENSG00000000005        NA        TNMD            tenomodulin       64102
    ENSG00000000419  0.175937        DPM1 dolichyl-phosphate m..        8813
    ENSG00000000457  0.961682       SCYL3 SCY1 like pseudokina..       57147
    ENSG00000000460  0.815805       FIRRM FIGNL1 interacting r..       55732
    ENSG00000000938        NA         FGR FGR proto-oncogene, ..        2268

## Pathway Analysis

For this analysis, we need 3 more packages that I can install with
`BiocManager::install( c("pathview", "gage", "gageData") )`. Now, we can
load these packages for use in our analysis:

``` r
library(pathview)
```

    ##############################################################################
    Pathview is an open source software package distributed under GNU General
    Public License version 3 (GPLv3). Details of GPLv3 is available at
    http://www.gnu.org/licenses/gpl-3.0.html. Particullary, users are required to
    formally cite the original Pathview paper (not just mention it) in publications
    or products. For details, do citation("pathview") within R.

    The pathview downloads and uses KEGG data. Non-academic uses may require a KEGG
    license agreement (details at http://www.kegg.jp/kegg/legal.html).
    ##############################################################################

``` r
library(gage)
```

``` r
library(gageData)
```

As input, gage wants a simple vecotr of importance (e.g. our log2
fold-change values) that has the correct gene IDs set as the `names()`.

``` r
x <-  c(barry=1, kris=5, ana=10)
x
```

    barry  kris   ana 
        1     5    10 

``` r
names(x) <- c("student1", "student2", "student3")
```

``` r
foldchanges <- res$log2FoldChange
names(foldchanges) <- res$entrez
```

``` r
# load my gene-sets/pathways
data(kegg.sets.hs)
keggres = gage(foldchanges, gsets=kegg.sets.hs)
```

What is in our gage results?

``` r
attributes(keggres)
```

    $names
    [1] "greater" "less"    "stats"  

Look at the top 3 “down regulated” KEGG pathways

``` r
head(keggres$less, 3)
```

                                          p.geomean stat.mean        p.val
    hsa05332 Graft-versus-host disease 0.0004250607 -3.473335 0.0004250607
    hsa04940 Type I diabetes mellitus  0.0017820379 -3.002350 0.0017820379
    hsa05310 Asthma                    0.0020046180 -3.009045 0.0020046180
                                            q.val set.size         exp1
    hsa05332 Graft-versus-host disease 0.09053792       40 0.0004250607
    hsa04940 Type I diabetes mellitus  0.14232788       42 0.0017820379
    hsa05310 Asthma                    0.14232788       29 0.0020046180

We can take any of these “pathways” via their KEGG hsa ID and our
`foldchanges` vector and see how our genes map to the pathway.

``` r
pathview(gene.data=foldchanges, pathway.id="hsa05310")
```

    'select()' returned 1:1 mapping between keys and columns

    Info: Working in directory /Users/nancycao/Desktop/UCSD/BIMM 143/bimm143_github/Week6_Lab12

    Info: Writing image file hsa05310.pathview.png

``` r
pathview(gene.data=foldchanges, pathway.id="hsa05332")
```

    'select()' returned 1:1 mapping between keys and columns

    Info: Working in directory /Users/nancycao/Desktop/UCSD/BIMM 143/bimm143_github/Week6_Lab12

    Info: Writing image file hsa05332.pathview.png

``` r
pathview(gene.data=foldchanges, pathway.id="hsa04940")
```

    'select()' returned 1:1 mapping between keys and columns

    Info: Working in directory /Users/nancycao/Desktop/UCSD/BIMM 143/bimm143_github/Week6_Lab12

    Info: Writing image file hsa04940.pathview.png

![](hsa05310.pathview.png) ![](hsa05332.pathview.png)

![](hsa04940.pathview.png)
