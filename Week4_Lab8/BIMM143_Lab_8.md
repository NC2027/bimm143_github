# Lab_8: Breast Cancer Mini Project
Nancy

- [Overview](#overview)
- [Exploratory Data Analysis](#exploratory-data-analysis)
  - [Preparing the Data](#preparing-the-data)
  - [Exploratory Data Analysis](#exploratory-data-analysis-1)
- [Principal Component Analysis](#principal-component-analysis)
  - [Interpreting PCA results](#interpreting-pca-results)
  - [Variance explained](#variance-explained)
  - [Communicating PCA results](#communicating-pca-results)
- [Hierarchical clustering](#hierarchical-clustering)
  - [Results of hierarchical
    clustering](#results-of-hierarchical-clustering)
  - [Selecting number of clusters](#selecting-number-of-clusters)
- [Using different methods](#using-different-methods)
- [Combining methods](#combining-methods)
- [Prediction](#prediction)

## Overview

Fine needle aspiration (FNA) of breast mass is a technique used to
sample abnormal tissue or cells for pathology.

Values in this data set describe characteristics of the cell nuclei
present in digitized images of a fine needle aspiration (FNA) of a
breast mass.

## Exploratory Data Analysis

### Preparing the Data

Downloaded the CSV file and place it in the same directory as the Quarto
Document:

``` r
# Save your input data file into your Project directory
fna.data <- "WisconsinCancer.csv"

# Use read.csv function to read the dataset
wisc.df <- read.csv(fna.data, row.names=1) #row.names makes the first column into a row label
```

Check the dataframe using `head()`

``` r
head(wisc.df)
```

             diagnosis radius_mean texture_mean perimeter_mean area_mean
    842302           M       17.99        10.38         122.80    1001.0
    842517           M       20.57        17.77         132.90    1326.0
    84300903         M       19.69        21.25         130.00    1203.0
    84348301         M       11.42        20.38          77.58     386.1
    84358402         M       20.29        14.34         135.10    1297.0
    843786           M       12.45        15.70          82.57     477.1
             smoothness_mean compactness_mean concavity_mean concave.points_mean
    842302           0.11840          0.27760         0.3001             0.14710
    842517           0.08474          0.07864         0.0869             0.07017
    84300903         0.10960          0.15990         0.1974             0.12790
    84348301         0.14250          0.28390         0.2414             0.10520
    84358402         0.10030          0.13280         0.1980             0.10430
    843786           0.12780          0.17000         0.1578             0.08089
             symmetry_mean fractal_dimension_mean radius_se texture_se perimeter_se
    842302          0.2419                0.07871    1.0950     0.9053        8.589
    842517          0.1812                0.05667    0.5435     0.7339        3.398
    84300903        0.2069                0.05999    0.7456     0.7869        4.585
    84348301        0.2597                0.09744    0.4956     1.1560        3.445
    84358402        0.1809                0.05883    0.7572     0.7813        5.438
    843786          0.2087                0.07613    0.3345     0.8902        2.217
             area_se smoothness_se compactness_se concavity_se concave.points_se
    842302    153.40      0.006399        0.04904      0.05373           0.01587
    842517     74.08      0.005225        0.01308      0.01860           0.01340
    84300903   94.03      0.006150        0.04006      0.03832           0.02058
    84348301   27.23      0.009110        0.07458      0.05661           0.01867
    84358402   94.44      0.011490        0.02461      0.05688           0.01885
    843786     27.19      0.007510        0.03345      0.03672           0.01137
             symmetry_se fractal_dimension_se radius_worst texture_worst
    842302       0.03003             0.006193        25.38         17.33
    842517       0.01389             0.003532        24.99         23.41
    84300903     0.02250             0.004571        23.57         25.53
    84348301     0.05963             0.009208        14.91         26.50
    84358402     0.01756             0.005115        22.54         16.67
    843786       0.02165             0.005082        15.47         23.75
             perimeter_worst area_worst smoothness_worst compactness_worst
    842302            184.60     2019.0           0.1622            0.6656
    842517            158.80     1956.0           0.1238            0.1866
    84300903          152.50     1709.0           0.1444            0.4245
    84348301           98.87      567.7           0.2098            0.8663
    84358402          152.20     1575.0           0.1374            0.2050
    843786            103.40      741.6           0.1791            0.5249
             concavity_worst concave.points_worst symmetry_worst
    842302            0.7119               0.2654         0.4601
    842517            0.2416               0.1860         0.2750
    84300903          0.4504               0.2430         0.3613
    84348301          0.6869               0.2575         0.6638
    84358402          0.4000               0.1625         0.2364
    843786            0.5355               0.1741         0.3985
             fractal_dimension_worst
    842302                   0.11890
    842517                   0.08902
    84300903                 0.08758
    84348301                 0.17300
    84358402                 0.07678
    843786                   0.12440

The diagnosis column is essentially the answer to our analysis, so we
will remove it: - M means malignant - B means benign

Let’s also save the expert’s “diagnosis” for use later when we have our
results from PCA etc.

``` r
# Store the Diagnosis column to check our analysis later on
diagnosis <- wisc.df$diagnosis

# We can use -1 here to remove the first column
wisc.data <- wisc.df[,-1]
```

### Exploratory Data Analysis

Let’s explore `wisc.data` and `diagnosis` and answer the following
questions:

> **Q1.** How many observations are in this dataset?

``` r
nrow(wisc.data)
```

    [1] 569

> **Q2.** How many of the observations have a malignant diagnosis?

``` r
sum(wisc.df$diagnosis == "M")
```

    [1] 212

``` r
table(wisc.df$diagnosis)
```


      B   M 
    357 212 

> **Q3.** How many variables/features in the data are suffixed with
> \_mean?

``` r
sum(table(grep("_mean", colnames(wisc.data))))
```

    [1] 10

## Principal Component Analysis

See if the data needs to be scaled by checking the mean and standard
deviation of the features (i.e. columns) of `wisc.data` to determine if
the data should be scaled. Use the colMeans() and apply() functions:

``` r
# Check column means and standard deviations
colMeans(wisc.data)
```

                radius_mean            texture_mean          perimeter_mean 
               1.412729e+01            1.928965e+01            9.196903e+01 
                  area_mean         smoothness_mean        compactness_mean 
               6.548891e+02            9.636028e-02            1.043410e-01 
             concavity_mean     concave.points_mean           symmetry_mean 
               8.879932e-02            4.891915e-02            1.811619e-01 
     fractal_dimension_mean               radius_se              texture_se 
               6.279761e-02            4.051721e-01            1.216853e+00 
               perimeter_se                 area_se           smoothness_se 
               2.866059e+00            4.033708e+01            7.040979e-03 
             compactness_se            concavity_se       concave.points_se 
               2.547814e-02            3.189372e-02            1.179614e-02 
                symmetry_se    fractal_dimension_se            radius_worst 
               2.054230e-02            3.794904e-03            1.626919e+01 
              texture_worst         perimeter_worst              area_worst 
               2.567722e+01            1.072612e+02            8.805831e+02 
           smoothness_worst       compactness_worst         concavity_worst 
               1.323686e-01            2.542650e-01            2.721885e-01 
       concave.points_worst          symmetry_worst fractal_dimension_worst 
               1.146062e-01            2.900756e-01            8.394582e-02 

``` r
apply(wisc.data,2,sd)
```

                radius_mean            texture_mean          perimeter_mean 
               3.524049e+00            4.301036e+00            2.429898e+01 
                  area_mean         smoothness_mean        compactness_mean 
               3.519141e+02            1.406413e-02            5.281276e-02 
             concavity_mean     concave.points_mean           symmetry_mean 
               7.971981e-02            3.880284e-02            2.741428e-02 
     fractal_dimension_mean               radius_se              texture_se 
               7.060363e-03            2.773127e-01            5.516484e-01 
               perimeter_se                 area_se           smoothness_se 
               2.021855e+00            4.549101e+01            3.002518e-03 
             compactness_se            concavity_se       concave.points_se 
               1.790818e-02            3.018606e-02            6.170285e-03 
                symmetry_se    fractal_dimension_se            radius_worst 
               8.266372e-03            2.646071e-03            4.833242e+00 
              texture_worst         perimeter_worst              area_worst 
               6.146258e+00            3.360254e+01            5.693570e+02 
           smoothness_worst       compactness_worst         concavity_worst 
               2.283243e-02            1.573365e-01            2.086243e-01 
       concave.points_worst          symmetry_worst fractal_dimension_worst 
               6.573234e-02            6.186747e-02            1.806127e-02 

``` r
wisc.pr <- prcomp(wisc.data, scale = TRUE)
```

``` r
summary(wisc.pr)
```

    Importance of components:
                              PC1    PC2     PC3     PC4     PC5     PC6     PC7
    Standard deviation     3.6444 2.3857 1.67867 1.40735 1.28403 1.09880 0.82172
    Proportion of Variance 0.4427 0.1897 0.09393 0.06602 0.05496 0.04025 0.02251
    Cumulative Proportion  0.4427 0.6324 0.72636 0.79239 0.84734 0.88759 0.91010
                               PC8    PC9    PC10   PC11    PC12    PC13    PC14
    Standard deviation     0.69037 0.6457 0.59219 0.5421 0.51104 0.49128 0.39624
    Proportion of Variance 0.01589 0.0139 0.01169 0.0098 0.00871 0.00805 0.00523
    Cumulative Proportion  0.92598 0.9399 0.95157 0.9614 0.97007 0.97812 0.98335
                              PC15    PC16    PC17    PC18    PC19    PC20   PC21
    Standard deviation     0.30681 0.28260 0.24372 0.22939 0.22244 0.17652 0.1731
    Proportion of Variance 0.00314 0.00266 0.00198 0.00175 0.00165 0.00104 0.0010
    Cumulative Proportion  0.98649 0.98915 0.99113 0.99288 0.99453 0.99557 0.9966
                              PC22    PC23   PC24    PC25    PC26    PC27    PC28
    Standard deviation     0.16565 0.15602 0.1344 0.12442 0.09043 0.08307 0.03987
    Proportion of Variance 0.00091 0.00081 0.0006 0.00052 0.00027 0.00023 0.00005
    Cumulative Proportion  0.99749 0.99830 0.9989 0.99942 0.99969 0.99992 0.99997
                              PC29    PC30
    Standard deviation     0.02736 0.01153
    Proportion of Variance 0.00002 0.00000
    Cumulative Proportion  1.00000 1.00000

> **Q4.** From your results, what proportion of the original variance is
> captured by the first principal component (PC1)?

- 0.4427 of the variance is captured by the first principal component

> **Q5.** How many principal components (PCs) are required to describe
> at least 70% of the original variance in the data?

- Three principal components explain 72.636% of the variance, so at
  least three.

> **Q6.** How many principal components (PCs) are required to describe
> at least 90% of the original variance in the data?

- Seven principal components explain 91.010% of the variance.

### Interpreting PCA results

``` r
biplot(wisc.pr)
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-10-1.png)

> **Q7.** What stands out to you about this plot? Is it easy or
> difficult to understand? Why?

- This plot is kind of difficult to understand because the datapoints
  are not clearly visible, and the numerous labels make it more
  confusing to interpret.

Let’s make a figure where each point is a patient:

``` r
library(ggplot2)

ggplot(wisc.pr$x) + 
  aes(PC1, PC2, col=diagnosis) + 
  geom_point()
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-11-1.png)

> **Q8.** Generate a similar plot for principal components 1 and 3. What
> do you notice about these plots?

- These PCA plots are much easier to look at and interpret. Each data
  point is clearly displayed, with colours distinguishing the diagnosis,
  and two clear clusters forming based on diagnosis.

``` r
ggplot(wisc.pr$x) + 
  aes(PC1, PC3, col=diagnosis) + 
  geom_point()
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-12-1.png)

### Variance explained

A scree plot shows how much variance each PC captures. We typically look
for an “elbow” — a point where adding more PCs gives diminishing
returns. This can help us decide how many PCs to consider for further
analysis. (Spoiler: some real data sets don’t have a perfect elbow, so
folks will often use a threshold like 70% or 90% cumulative variance
instead.)

``` r
# Calculate variance of each component
pr.var <- wisc.pr$sdev^2
head(pr.var)
```

    [1] 13.281608  5.691355  2.817949  1.980640  1.648731  1.207357

``` r
# Variance explained by each principal component: pve
pve <- pr.var / sum(pr.var)

# Plot variance explained for each principal component
plot(c(1,pve), xlab = "Principal Component", 
     ylab = "Proportion of Variance Explained", 
     ylim = c(0, 1), type = "o")
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-14-1.png)

``` r
# Alternative scree plot of the same data, note data driven y-axis
barplot(pve, ylab = "Percent of Variance Explained",
     names.arg=paste0("PC",1:length(pve)), las=2, axes = FALSE)
axis(2, at=pve, labels=round(pve,2)*100 )
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-15-1.png)

### Communicating PCA results

The loading vector (`wisc.pr$rotation`) tells us which original
measurements contribute most to each PC.

A large PC1 loading value (positive or negative) for one of the 30
original measurements (i.e. features/columns we started with), for
example, would suggest that this feature is an important driver of the
variation we see in the score plot and thus helpful for distinguishing
“M” from “B” samples. Let’s check which features matter most to PC1.

> **Q9.** For the first principal component, what is the component of
> the loading vector (i.e. wisc.pr\$rotation\[,1\]) for the feature
> `concave.points_mean`? This tells us how much this original feature
> contributes to the first PC. Are there any features with larger
> contributions than this one?

- The component of `concave.points_mean` indicates it contributes around
  0.26 to the loading vector.
- There are no other features that contribute more than
  `concave.points_mean`

``` r
wisc.pr$rotation[,1]
```

                radius_mean            texture_mean          perimeter_mean 
                -0.21890244             -0.10372458             -0.22753729 
                  area_mean         smoothness_mean        compactness_mean 
                -0.22099499             -0.14258969             -0.23928535 
             concavity_mean     concave.points_mean           symmetry_mean 
                -0.25840048             -0.26085376             -0.13816696 
     fractal_dimension_mean               radius_se              texture_se 
                -0.06436335             -0.20597878             -0.01742803 
               perimeter_se                 area_se           smoothness_se 
                -0.21132592             -0.20286964             -0.01453145 
             compactness_se            concavity_se       concave.points_se 
                -0.17039345             -0.15358979             -0.18341740 
                symmetry_se    fractal_dimension_se            radius_worst 
                -0.04249842             -0.10256832             -0.22799663 
              texture_worst         perimeter_worst              area_worst 
                -0.10446933             -0.23663968             -0.22487053 
           smoothness_worst       compactness_worst         concavity_worst 
                -0.12795256             -0.21009588             -0.22876753 
       concave.points_worst          symmetry_worst fractal_dimension_worst 
                -0.25088597             -0.12290456             -0.13178394 

## Hierarchical clustering

Hierarchical clustering on the original data is not useful:

``` r
# First scale the wisc.data data and assign the result to data.scaled.
data.scaled <- scale(wisc.data)

# Next, calculate the (Euclidean) distances between all pairs of observations in the new scaled dataset and assign the result to data.dist.
data.dist <- dist(data.scaled)
```

``` r
# Create a hierarchical clustering model using complete linkage. Manually specify the method argument to hclust() and assign the results to wisc.hclust.
wisc.hclust <- hclust(data.dist, method="complete")
```

### Results of hierarchical clustering

> **Q10.** Using the plot() and abline() functions, what is the height
> at which the clustering model has 4 clusters?

- The clustering model has 4 clusters at around a height of 18.

``` r
plot(wisc.hclust)

abline(wisc.hclust, col="red", lty=2)
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-19-1.png)

### Selecting number of clusters

Use cutree() to cut the tree so that it has 4 clusters. Assign the
output to the variable wisc.hclust.clusters.

``` r
wisc.hclust.clusters <- cutree(wisc.hclust, k=4)
```

We can use the table() function to compare the cluster membership to the
actual diagnoses.

``` r
table(wisc.hclust.clusters, diagnosis)
```

                        diagnosis
    wisc.hclust.clusters   B   M
                       1  12 165
                       2   2   5
                       3 343  40
                       4   0   2

False Positives: 6 True Positives: 165 True Negatives: 351 False
Negatives: 47

**Sensitivity** (how well you find the true positives) refers to a
test’s ability to correctly detect ill patients who do have the
condition. In our example here the sensitivity is the total number of
samples in the cluster identified as predominantly malignant (cancerous)
divided by the total number of known malignant samples. In other words:
TP/(TP+FN).

**Specificity** (how well you find the true negatives) relates to a
test’s ability to correctly reject healthy patients without a condition.
In our example specificity is the proportion of benign (not cancerous)
samples in the cluster identified as predominantly benign that are known
to be benign. In other words: TN/(TN+FP).

## Using different methods

> **Q12.** Which method gives your favorite results for the same
> data.dist dataset? Explain your reasoning.

- I like `ward.D2` because it generates two clear clusters, which makes
  sense for our data because there are two general categories of either
  malignant or benign breast cancer.

``` r
wisc.hclust <- hclust(data.dist, method="ward.D2")

plot(wisc.hclust)
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-22-1.png)

## Combining methods

``` r
## Use the distance along the first 7 PCs for clustering i.e. wisc.pr$x[, 1:7]
d <- dist(wisc.pr$x[, 1:7])
```

``` r
wisc.pr.hclust <- hclust(d, method="ward.D2")
```

``` r
grps <- cutree(wisc.pr.hclust, k=2)
table(grps)
```

    grps
      1   2 
    216 353 

Cross-table to show how many B and M reside in each of my two clusters:

``` r
table(grps,diagnosis)
```

        diagnosis
    grps   B   M
       1  28 188
       2 329  24

``` r
# Cut this hierarchical clustering model into 2 clusters and assign the results to wisc.pr.hclust.clusters.
wisc.pr.hclust.clusters <- cutree(wisc.pr.hclust, k=2)
```

``` r
table(wisc.pr.hclust.clusters, diagnosis)
```

                           diagnosis
    wisc.pr.hclust.clusters   B   M
                          1  28 188
                          2 329  24

``` r
# comparison to wisc.hclust.clusters
table(wisc.hclust.clusters, diagnosis)
```

                        diagnosis
    wisc.hclust.clusters   B   M
                       1  12 165
                       2   2   5
                       3 343  40
                       4   0   2

> **Q14.** How well do the hierarchical clustering models you created in
> the previous sections (i.e. without first doing PCA) do in terms of
> separating the diagnoses? Again, use the table() function to compare
> the output of each model (wisc.hclust.clusters and
> wisc.pr.hclust.clusters) with the vector containing the actual
> diagnoses.

- Without PCA, the previous clustering models did not align with the
  diagnoses, in that these models cluster into 4 different groups while
  in actuality, only two are clinically relevant: malignant vs benign.
  Clustering by PCA revealed a more relevant separation of two major
  clusters that are consistent with the end diagnoses of either
  malignant or benign.

## Prediction

Here we read new FNA from UM

``` r
new <- read.csv("new_samples.csv")
npc <- predict(wisc.pr, newdata=new)
```

``` r
plot(wisc.pr$x[,1:2], col=grps)
points(npc[,1], npc[,2], col="blue", pch=16, cex=3)
text(npc[,1], npc[,2], c(1,2), col="white")
```

![](BIMM143_Lab_8_files/figure-commonmark/unnamed-chunk-31-1.png)

> **Q16.** Which of these new patients should we prioritize for follow
> up based on your results?

- We should prioritize patients in cluster 1, as they are predicted to
  have a malignant form of breast cancer.
