# Lab7_Machine_Learning
Nancy

- [Background](#background)
- [K-means](#k-means)
- [Hierarchical Clustering](#hierarchical-clustering)
- [Principal Component Analysis
  (PCA)](#principal-component-analysis-pca)
  - [Analysis of UK Food Data](#analysis-of-uk-food-data)
  - [Data Import](#data-import)
  - [Spotting major differences and
    trends](#spotting-major-differences-and-trends)
  - [Pairs plots and heatmaps](#pairs-plots-and-heatmaps)
- [PCA to the rescue!](#pca-to-the-rescue)
- [Digging deeper (variable
  loadings)](#digging-deeper-variable-loadings)

## Background

Today we will explore some core machine learning methods that are very
popular in bioinformatics. These include **clustering** and
dimensionality **reduction**.

## K-means

The main function of “base R” for K-means clustering is called
`kmeans()`

Before we go too deep, let’s make up some “simple” data that we can
cluster and know if we are getting good results or not.

- the n argument tells you how many things you want:

``` r
rnorm(10)
```

     [1] -1.8777495  0.3406470 -0.3824709  0.7713343  0.5091394  0.2935741
     [7] -1.0431302 -1.0813875 -1.8049707 -0.8804164

If you plot a histogram of these generated values from `rnorm()`, should
get a normal distribution centered at 0.

``` r
hist(rnorm(10000))
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at -3 and a second set with a mean of +3

``` r
tmp <- c(rnorm(30, mean = -3), rnorm(30, mean = 3)) # puts both distributions in one vector

x <- cbind(x=tmp, y=rev(tmp)) # combine everything in the vector into a column
```

``` r
plot(x)
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-4-1.png)

Now try `kmeans()` on this input data `x`

``` r
k <- kmeans(x, centers = 2)
k
```

    K-means clustering with 2 clusters of sizes 30, 30

    Cluster means:
              x         y
    1  3.285235 -2.991152
    2 -2.991152  3.285235

    Clustering vector:
     [1] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 1 1 1 1 1 1 1 1
    [39] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1

    Within cluster sum of squares by cluster:
    [1] 54.66983 54.66983
     (between_SS / total_SS =  91.5 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

To get to the resutlts, we can use `k$dign` etc. to access teach
component result:

> Q. How many points are in each cluster?

``` r
k$size
```

    [1] 30 30

> Q. WHat “component” of your results object cdetails cluster
> membership?

``` r
k$cluster
```

     [1] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 1 1 1 1 1 1 1 1
    [39] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1

> Q. What “component” of your results object details cluster centers?

``` r
k$centers
```

              x         y
    1  3.285235 -2.991152
    2 -2.991152  3.285235

> Q. Make a results figure of our data with points coloured by cluster
> along with cluster centers?

``` r
plot(x, col=c(k$cluster)) # colour by cluster by making the membership into a vector
points(k$centers, col="blue", pch=15)
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-9-1.png)

> Q. Run kmeans again and cluster into 4 clusters, producing a results
> figure with points coloured by cluster and showing the cluster
> centers?

``` r
k4 <- kmeans(x, centers = 4)

plot(x, col=c(k4$cluster))
points(k4$centers, col="blue", pch=15)
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-10-1.png)

The above plot of 4 clusters shows that you need to tell K-means the
number of clusters (i.e. set `centers=2`)

One approach is to try different values for centers and pick the best
one:

``` r
ans <- NULL

for(i in 1:10) {
  km <- kmeans(x, centers = i) # set the number of centers to change each time
  ans <- c(ans, km$tot.withinss)
}
```

``` r
plot(ans, typ="o", 
     xlab="Number of Clusters", 
     ylab="Total sum of Squares Distance")
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-12-1.png)

At Cluster = 2, you get the biggest capture of spread for the least
number of clusters.

## Hierarchical Clustering

The main function for in “base” R for Hierarchical Clustering is called
`hclust()`

This function does not take your “raw” data for clusterinf. You must
first build a distance matrix for your data and pass that input for
`hclust()`

``` r
d <- dist(x)
hc <- hclust(d)
hc
```


    Call:
    hclust(d = d)

    Cluster method   : complete 
    Distance         : euclidean 
    Number of objects: 60 

``` r
plot(hc) # can plot result hc
abline(h=8, col="red")
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-14-1.png)

Plot above shows each data point as a \# label. Main thing to pay
attention to is the horizontal lines –\> tells you the partitioning of
the data

- Bottom-Up approach starts with each data point as its own cluster and
  joins them
- Goal post height (cross bars) tells you how closely data points are
  from each other
- Then pick a cut point based on the distance of the goal post

Once we have our `hclust` object (our “tree”, or “cluster dendrogram”),
we can cut the “tree” to reveal the clustering pattern:

``` r
grps <- cutree(hc, h=8) # returns which cluster each data point belongs to
```

You can use either `h=` or `k=` argunents to `cutree()`

``` r
cutree(hc, k=4) # k tells cutree to cut into four branches or clusters
```

     [1] 1 1 1 1 1 2 1 1 1 1 2 1 1 1 2 1 2 1 1 2 1 2 1 1 2 1 1 1 1 1 3 3 3 3 3 4 3 3
    [39] 4 3 4 3 3 4 3 4 3 3 3 4 3 3 3 3 4 3 3 3 3 3

> Q. Make a plot of input data `x` with your clusters from `hclust()`
> (i.e. coloured by cluster membership from cutting the tree)?

``` r
plot(x, col=grps)
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-17-1.png)

## Principal Component Analysis (PCA)

PCA is a dimensionality reduction method that is popular for revealing
patterns in complex datasets.

### Analysis of UK Food Data

Let’s look at some data on eating habits of folks from the UK to see if
there are patterns and trends that have some regions being different
from others.

### Data Import

The data is made available as a CSV format so we can use
\`read.csv()\`\`:

``` r
x <- read.csv("https://tinyurl.com/UK-foods", row.names = 1)
x
```

                        England Wales Scotland N.Ireland
    Cheese                  105   103      103        66
    Carcass_meat            245   227      242       267
    Other_meat              685   803      750       586
    Fish                    147   160      122        93
    Fats_and_oils           193   235      184       209
    Sugars                  156   175      147       139
    Fresh_potatoes          720   874      566      1033
    Fresh_Veg               253   265      171       143
    Other_Veg               488   570      418       355
    Processed_potatoes      198   203      220       187
    Processed_Veg           360   365      337       334
    Fresh_fruit            1102  1137      957       674
    Cereals                1472  1582     1462      1494
    Beverages                57    73       53        47
    Soft_drinks            1374  1256     1572      1506
    Alcoholic_drinks        375   475      458       135
    Confectionery            54    64       62        41

> **Q1.** How many rows and columns are in your new data frame named x?
> What R functions could you use to answer this questions?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 4

> **Q2.** Which approach to solving the ‘row-names problem’ mentioned
> above do you prefer and why? Is one approach more robust than another
> under certain circumstances?

- I prefer using `row.names=1` over `rownames(x)` because it organizes
  the dataset from the beginning without having to add an extra section
  of code.

### Spotting major differences and trends

Some Plots:

``` r
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-20-1.png)

> **Q3:** Changing what optional argument in the above barplot()
> function results in the following plot?

- Changing the the argument `beside` to `False` gives a stacked bar
  plot, as it no longer positions the bars side by side.

Can plot as a stacked bar, but visual not extremely helpful:

``` r
barplot(as.matrix(x), beside=F, col=rainbow(nrow(x)))
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-21-1.png)

Convert long format to one row per measurement

``` r
library(tidyr)

# Convert data to long format for ggplot with `pivot_longer()`
x_long <- x |> 
          tibble::rownames_to_column("Food") |> 
          pivot_longer(cols = -Food, 
                       names_to = "Country", 
                       values_to = "Consumption")

dim(x_long)
```

    [1] 68  3

``` r
head(x_long)
```

    # A tibble: 6 × 3
      Food            Country   Consumption
      <chr>           <chr>           <int>
    1 "Cheese"        England           105
    2 "Cheese"        Wales             103
    3 "Cheese"        Scotland          103
    4 "Cheese"        N.Ireland          66
    5 "Carcass_meat " England           245
    6 "Carcass_meat " Wales             227

Create a grouped bar plot

``` r
library (ggplot2)

ggplot(x_long) +
  aes(x = Country, y = Consumption, fill = Food) +
  geom_col(position = "dodge") +
  theme_bw()
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-24-1.png)

``` r
ggplot(x_long) +
  aes(x = Country, y = Consumption, fill = Food) +
  geom_col(position = "stack") +
  theme_bw()
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-25-1.png)

> **Q4:** Changing what optional argument in the above ggplot() code
> results in a stacked barplot figure?

- changing the argument `position` in `geom_col()` to `"stack"` creates
  a stacked barplot figure.

### Pairs plots and heatmaps

> **Q5:** We can use the pairs() function to generate all pairwise plots
> for our countries. Can you make sense of the following code and
> resulting figure? What does it mean if a given point lies on the
> diagonal for a given plot?

- The pairs plot shows every country compared against one another
- Points lying on the diagonal mean that between two particular
  countries, their consumption of that food is the exact same.

One plot that can be useful for relatively small datasets is a `pairs()`
plot:

``` r
pairs(x, col=rainbow(nrow(x)), pch=16) # pairs each country against another and plots
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-26-1.png)

``` r
library(pheatmap)

pheatmap( as.matrix(x) )
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-27-1.png)

> **Q6.** Based on the pairs and heatmap figures, which countries
> cluster together and what does this suggest about their food
> consumption patterns? Can you easily tell what the main differences
> between N. Ireland and the other countries of the UK in terms of this
> data-set?

- Ireland seems to cluster furthest from the other countries.
- I can kind of tell that N. Ireland has a greater consumption of fresh
  potatoes than the other three.

> **Key-point** Even relatively small datasets can prove challenging to
> interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets.

## PCA to the rescue!

The main function in “base” R for PCA is called `prcomp()`:

This function will require the transpose of our dataset

``` r
pca <- prcomp(t(x)) # t() will rotate the rows and columns, so rows will become columns
```

We can see how well our PCA results are doing in terms of the *variance
captured* from the original data in each PC.

``` r
summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by looking:

``` r
attributes(pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` is our main result. We can use it to make a results
figure often called a PCA plot (or score-plot).

``` r
pca$x # outputs the values for each country along the new axes
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -9.152022e-15
    Wales     -240.52915 -224.646925 -56.475555  5.560040e-13
    Scotland   -91.86934  286.081786 -44.415495 -6.638419e-13
    N.Ireland  477.39164  -58.901862  -4.877895  1.329771e-13

> **Q7.** Complete the code below to generate a plot of PC1 vs PC2. The
> second line adds text labels over the data points.

``` r
# Create a data frame for plotting
df <- as.data.frame(pca$x)
df$Country <- rownames(df)

# Plot PC1 vs PC2 with ggplot
ggplot(pca$x) +
  aes(x = PC1, y = PC2, label = rownames(pca$x)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-32-1.png)

> **Q8.** Customize your plot so that the colors of the country names
> match the colors in our UK and Ireland map and table at start of this
> document.

``` r
library(ggplot2)

ggplot(pca$x) +
  aes(PC1, PC2, label = rownames(pca$x)) + 
  geom_point(col=c("orange", "red", "blue", "darkgreen")) +
  geom_text(vjust = -0.5, col=c("orange", "red", "blue", "darkgreen"))
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-33-1.png)

## Digging deeper (variable loadings)

A “loadings” plot can show us how the original dimensions/variables
contribute to our new PC axis. This is detailed in the `pca$rotation`
component of our result object:

``` r
pca$rotation
```

                                 PC1          PC2         PC3          PC4
    Cheese              -0.056955380  0.016012850  0.02394295 -0.409382587
    Carcass_meat         0.047927628  0.013915823  0.06367111  0.729481922
    Other_meat          -0.258916658 -0.015331138 -0.55384854  0.331001134
    Fish                -0.084414983 -0.050754947  0.03906481  0.022375878
    Fats_and_oils       -0.005193623 -0.095388656 -0.12522257  0.034512161
    Sugars              -0.037620983 -0.043021699 -0.03605745  0.024943337
    Fresh_potatoes       0.401402060 -0.715017078 -0.20668248  0.021396007
    Fresh_Veg           -0.151849942 -0.144900268  0.21382237  0.001606882
    Other_Veg           -0.243593729 -0.225450923 -0.05332841  0.031153231
    Processed_potatoes  -0.026886233  0.042850761 -0.07364902 -0.017379680
    Processed_Veg       -0.036488269 -0.045451802  0.05289191  0.021250980
    Fresh_fruit         -0.632640898 -0.177740743  0.40012865  0.227657348
    Cereals             -0.047702858 -0.212599678 -0.35884921  0.100043319
    Beverages           -0.026187756 -0.030560542 -0.04135860 -0.018382072
    Soft_drinks          0.232244140  0.555124311 -0.16942648  0.222319484
    Alcoholic_drinks    -0.463968168  0.113536523 -0.49858320 -0.273126013
    Confectionery       -0.029650201  0.005949921 -0.05232164  0.001890737

``` r
ggplot(pca$rotation) + 
  aes(PC1, row.names(pca$rotation)) + 
  geom_col()
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-35-1.png)

``` r
## Lets focus on PC1 as it accounts for > 90% of variance 
ggplot(pca$rotation) +
  aes(x = PC1, 
      y = reorder(rownames(pca$rotation), PC1)) +
  geom_col(fill = "steelblue") +
  xlab("PC1 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-36-1.png)

> **Q9:** Generate a similar ‘loadings plot’ for PC2. What two food
> groups feature prominantely and what does PC2 maninly tell us about?

- Soft drinks and alcoholic drinks are the most prominent food groups in
  PC2, suggesting that N. Ireland has a different beverage preference
  compared with the other countries, in addition to their consumption of
  fresh potatoes.

``` r
ggplot(pca$rotation) +
  aes(x = PC2, 
      y = reorder(rownames(pca$rotation), PC2)) +
  geom_col(fill = "steelblue") +
  xlab("PC1 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](Lab7_Machine_Learning_files/figure-commonmark/unnamed-chunk-37-1.png)
