# Week9_Lab17_HW
Nancy

- [Section 4: Population Scale
  Analysis](#section-4-population-scale-analysis)

## Section 4: Population Scale Analysis

One sample is obviously not enough to know what is happening in a
population. You are interested in assessing genetic differences on a
population scale. So, you processed about ~230 samples and did the
normalization on a genome level. Now, you want to find whether there is
any association of the 4 asthma-associated SNPs (rs8067378…) on ORMDL3
expression.

This is the final file you got:
`https://bioboot.github.io/bggn213_W19/class- material/rs8067378_ENSG00000172057.6.txt`.
The first column is sample name, the second column is genotype and the
third column are the expression values.

> **Q13:** Read this file into R and determine the sample size for each
> genotype and their corresponding median expression levels for each of
> these genotypes. Hint: The read.table(), summary() and boxplot()
> functions will likely be useful here. There is an example R script
> online to be used ONLY if you are struggling in vein. Note that you
> can find the medium value from saving the output of the boxplot()
> function to an R object and examining this object. There is also the
> medium() and summary() function that you can use to check your
> understanding.

``` r
data <- read.table("https://bioboot.github.io/bggn213_W19/class-material/rs8067378_ENSG00000172057.6.txt", header = TRUE)

head(data)
```

       sample geno      exp
    1 HG00367  A/G 28.96038
    2 NA20768  A/G 20.24449
    3 HG00361  A/A 31.32628
    4 HG00135  A/A 34.11169
    5 NA18870  G/G 18.25141
    6 NA11993  A/A 32.89721

``` r
# Determine the sample size for each genotype and their corresponding median expression levels for each of these genotype 

sample_size <- table(data$geno)
median_expression <- tapply(data$exp, data$geno, median)

sample_size
```


    A/A A/G G/G 
    108 233 121 

``` r
median_expression
```

         A/A      A/G      G/G 
    31.24847 25.06486 20.07363 

> **Q14:** Generate a boxplot with a box per genotype, what could you
> infer from the relative expression value between A/A and G/G displayed
> in this plot? Does the SNP effect the expression of ORMDL3? Hint: An
> example boxplot is provided overleaf – yours does not need to be as
> polished as this one.

``` r
boxplot(data$exp ~ data$geno, main = "Expression Level by Genotype", xlab = "Genotype", ylab = "Expression")
```

![](Week9_Lab17_HW_files/figure-commonmark/unnamed-chunk-3-1.png)

The relative expression value of G/G is lower than A/A by 50%, which
suggests the SNP may decrease the expression of ORMDL3.
