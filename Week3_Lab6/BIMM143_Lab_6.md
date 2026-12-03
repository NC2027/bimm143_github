# Class_6_R_Functions
Nancy (200137251)

- [Background](#background)
- [A first function](#a-first-function)
- [Write a generate_dna() function](#write-a-generate_dna-function)
- [Random Protein Sequence](#random-protein-sequence)
- [BLAST search against nr - are our peptides “unique in
  nature”?](#blast-search-against-nr---are-our-peptides-unique-in-nature)
- [Connecting your findings to immunology (MHC class II and T-cell
  activation)](#connecting-your-findings-to-immunology-mhc-class-ii-and-t-cell-activation)

## Background

All functions in R have at least 3 things:

- a *name* (we pick that and use it to call the function)
- input *arguments* (one or more comma separated inputs that go inside
  the brackets when we call the function)
- the *body* (the lines of R code that do the work of the function)

## A first function

Here we will create a function `add()` to add numbers together.

> **Q1a.** Your first version of the function should add two input
> numbers together. For example, add(4,7) should return 11. \[1 pt\]

``` r
add <- function(x, y) {
  x + y
}
```

Let’s test our new function

``` r
add(1, 100)
```

    [1] 101

When arguments are missing (compared to what was defined in the
function), you will get an error. For example, the following functions
contain only one argument and will result in an error:

- `add(10)`
- `add(y=10)`

**Input arguments can have defaults** If you only want to edit one of
the parameters, you can include a default value for `y=0` in the
function to prevent an error message:

- `add <- function(x, y=0) {x + y}`

**If you pass in more arguments than was previously set**

- set 2 but have 3 arguments
- `add(1, 10, 100)` results in an error

> **Q1b.** For your second version, adapt your first function so it can
> take a single input vector or two inputs as before. For example,
> add(4, 7) and add( c(4,7,10) ). \[1 pt\]

``` r
add <- function(x, y=0, z=0) {
  sum(x,y,z)
}
```

Test this function

``` r
add(4,7)
```

    [1] 11

``` r
add( c(4, 7, 10) )
```

    [1] 21

> **Q1c.** Finally, on your own (outside of class) create a third
> version of your function that can add any number of inputs that the
> user provides. For example, add(1, 2, 3, -4) should return 2. Hint:
> explore the … (dots) argument or the base R function sum(). \[2 pts\]

``` r
add <- function(...) {
  sum(...)
}
```

Test the function

``` r
add(1, 2, 3, 4, 5, 6)
```

    [1] 21

``` r
add(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
```

    [1] 55

``` r
add(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)
```

    [1] 120

## Write a generate_dna() function

> **Q2a.** Your first version should return a multi-element vector of
> single character nucleotides. For example generate_dna(6) might return
> “A”, “T”, “T”, “G”, “A”, “C”. \[1 pt\]

Useful base R functions that you may (or may not) find useful for this
lab include: `sample()`, `paste()`, `paste0()`, `if()`, `for()`,
`sapply()`, `nchar()`, and `cat()`.

The `sample()` function looks useful. There are two **required
arguments** (i.e. inputs I must give that don’t have a default value)

- x tells you the sample range
- size determines how many numbers are generated
- the remaining arguments are set to default

``` r
  sample(x=1:10, size=1)
```

    [1] 1

We can use this with “A”, “C”, “G”, and “T” as input X to make random
nucleotide sequences:

- make sure x is a vector

``` r
sample(x=c("A", "C", "G", "T"), size=2)
```

    [1] "G" "C"

If you change size to greater than the number of elements in x, will get
an error because the function by default does not replace elements that
have been sampled/chosen. Must change default argument from
`replace = FALSE` to `replace = TRUE`

``` r
sample(x=c("A", "C", "G", "T"), size=10, replace = TRUE)
```

     [1] "C" "T" "G" "A" "T" "C" "C" "T" "T" "T"

We have a working snipet of code that does something useful and can
serve as the body of our first `generate_dna()` function.

``` r
generate_dna <- function(len) {
  sample(x=c("A", "C", "G", "T"), size=len, replace = TRUE)
}
```

``` r
generate_dna(30)
```

     [1] "A" "T" "G" "G" "C" "T" "C" "A" "A" "T" "C" "G" "G" "G" "A" "C" "C" "T" "G"
    [20] "A" "T" "C" "T" "C" "A" "G" "G" "G" "A" "C"

> **Q2b.** Your second version should optionally be able to return
> either a multi-element vector of single character nucleotides (as
> before) or a single character string (not a vector of single letters
> but a single vector of multiple letters). For example “AAGGCTG”. \[1
> pt\]

The functions `paste()`, `paste0()`, and `if()` may be useful here…

- in `paste()`, if `collapse=""`, characters are joined by no space:

``` r
paste( c("A", "C", "A"), collapse= "")
```

    [1] "ACA"

Let’s test the `if()` function first:

``` r
flag <- TRUE
if(flag) {
  cat("Look at me! We are in here")
} else {
  cat("Noooooooo!")
}
```

    Look at me! We are in here

Let’s combine these two into our function:

``` r
generate_dna <- function(len, collapse=FALSE) {
  # Multi-element nucleotide vector 
  s <- sample(x=c("A", "C", "G", "T"), size=len, replace = TRUE) # store the sequence as s
  
  if(collapse) {
  # Make a single element vector 
    s <- paste(s, collapse="")
  }
  return(s)
}
```

Check the function works:

``` r
generate_dna(6, collapse=T)
```

    [1] "TCTATG"

``` r
generate_dna(6, collapse=F)
```

    [1] "A" "G" "C" "T" "T" "G"

``` r
generate_dna(6) #the default was set to FALSE, so if the collapse argument is not specific, will outut a multi-element vector
```

    [1] "T" "A" "T" "A" "A" "A"

> **Q2c.** Finally, create a final version of your function that prints
> out a FASTA format sequence with an id line indicating the sequence
> length. For example:

Code so far:

``` r
  len <- 9
  paste(">length", len, sep="")
```

    [1] ">length9"

``` r
generate_dna <- function(len, fasta=FALSE) {
  # Multi-element nucleotide vector 
  s <- sample(x=c("A", "C", "G", "T"), size=len, replace = TRUE) # store the sequence as s
  
  if(fasta) {
    # Make a single element vector 
    s <-  paste(s, collapse="")
    
    # Add FASTA ID line
    id <- paste(">length", len, sep="")
    s <- paste (id, s, sep="\n")
    
    # stick them together
    cat(s)
  }
  return(s)
}
```

Let’s test it

``` r
x <- generate_dna(10, fasta=T)
```

    >length10
    TTATACGCGA

> **Q3.** Write a function generate_protein() that returns a random
> peptide/protein sequence of a length specified by the user. For
> example generate_protein(6) might return “WQRTAG”. Your function
> should:

- Use the single-letter code for all 20 standard amino acids and no
  other letters (see earlier list at the beginning of this handout)and
  include clear comments that explain each step of your function. \[2
  pts\]

``` r
# define the function
generate_protein <- function(len, fasta=FALSE) {
  # set the sample as all possible one-letter amino acid codes
  aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")
  
  # create random protein sequence and ensure repeats are allowed with replace=TRUE
  s <- sample(x=aa, size=len, replace=TRUE)
  
  if(fasta) {
    # Make a single element vector 
    s <- paste(s, collapse="")
   
    # Add FASTA ID line
    id <- paste(">length", len, sep="")
    s <- paste (id, s, "\n", sep="\n")
    # stick them together
    cat(s)
  }
  return(s)
}
```

Test the function:

``` r
generate_protein(5, fasta=TRUE)
```

    >length5
    PLNKI

    [1] ">length5\nPLNKI\n\n"

## Random Protein Sequence

> **Q4.** Generate random protein sequences of length 6 to 13

Adapt and use your generate_protein() function to generate a series of
random protein sequences ranging from 6 to 13 amino acids in length (one
sequence per length). Take advantage of the base R function for() or
sapply() so that you do not have to call generate_protein() eight times
by hand.Be sure to format your results in FASTA format ready to paste or
upload as a query to NCBI BLASTp.

Without the functions `for()` or `sapply()`

``` r
x <- generate_protein(6, fasta=TRUE)
```

    >length6
    LMQWQC

``` r
x <- generate_protein(7, fasta=TRUE)
```

    >length7
    STAYLYY

``` r
x <- generate_protein(8, fasta=TRUE)
```

    >length8
    SSCHCKSF

We can use a `for()` loop to iterate:

``` r
for(i in 1:10) {
  cat(i)
}
```

    12345678910

Using the for loop:

``` r
for(len in 6:13) {
  x <- generate_protein(len, fasta=TRUE)
}
```

    >length6
    RWTNVF

    >length7
    GHERELD

    >length8
    PGLREMCL

    >length9
    SSWVIQIEQ

    >length10
    PCWIFENTEG

    >length11
    ILNRWASDWHQ

    >length12
    KDCTLLNQAEEN

    >length13
    EWSMRGDMWTHWV

Using `sapply()`

``` r
sapply(6:13, generate_protein, fasta=T)
```

    >length6
    EGICDD

    >length7
    MCRRIHT

    >length8
    QCHPDNDS

    >length9
    KCQYMREHW

    >length10
    TRCGEYPQCL

    >length11
    HLDVTLDKLGQ

    >length12
    FYCILFMKVMFH

    >length13
    WGRFFYLGTWFVE

    [1] ">length6\nEGICDD\n\n"         ">length7\nMCRRIHT\n\n"       
    [3] ">length8\nQCHPDNDS\n\n"       ">length9\nKCQYMREHW\n\n"     
    [5] ">length10\nTRCGEYPQCL\n\n"    ">length11\nHLDVTLDKLGQ\n\n"  
    [7] ">length12\nFYCILFMKVMFH\n\n"  ">length13\nWGRFFYLGTWFVE\n\n"

## BLAST search against nr - are our peptides “unique in nature”?

> Take your FASTA-formatted peptides from Q4 and run them as a single
> BLASTp search against the Non-redundant protein sequences (nr)
> database at https://blast.ncbi.nlm.nih.gov/.

For this question do not restrict the organism (leave the Organism field
blank so that the full nr database is searched).For each of your 8
peptides (lengths 6 through 13), inspect the top hit and record:

- the % identity of the best hit, and
- the % query coverage of the best hit.

We will define a peptide as “unique in nature” (in the specific sense
used in this lab) if no match exists with 100% coverage AND 100%
identity to a sequence already in nr. Note that this is a conservative
definition — a short exact match may still exist as a sub-string of a
longer protein, and will typically be reported by BLASTp with 100%
identity but less than 100% coverage of the subject (which we are not
using here). In your quarto report create a fill in table along the
lines of the following: \[2 pts\]

Instructions

- to go BLAST
- paste all your sequences as one chunk
- change “results for” to individually go to each length peptide and
  check best %cover and %identity
- if 100% for both, then not unique; seen in nature
- at what length do these sequences become unique

| Length | % Coverage | % Identity | Unique (Y/N) |
|--------|------------|------------|--------------|
| 6      | 100        | 100        | N            |
| 7      | 100        | 100        | N            |
| 8      | 100        | 87.5       | Y            |
| 9      | 89         | 100        | Y            |
| 10     | 90         | 100        | Y            |
| 11     | 91         | 80         | Y            |
| 12     | 83         | 90         | Y            |
| 13     | 85         | 81.82      | Y            |

> **Q5a.** At which sequence length do your randomly generated peptides
> start to look “unique in nature” (i.e. no 100% coverage + 100%
> identity hit)? \[1 pt\]

- For my randomly generated sequences, these peptides become unique at
  around 8 amino acids, but for our class, it was around 9 amino acids.

> **Q5b.** Speculate why very short random peptides are almost always
> found in nr, while longer ones typically are not. Your answer should
> refer both to the size of the sequence space (20𝐿 for a peptide of
> length 𝐿) and to the size of the known protein universe. \[1 pt\]

- Longer random peptides are not easily found in nr because the
  combinations that can be created from 20 different amino acids to form
  a 9 sequence peptide makes the probability very low (20^9) for this
  exact sequence to appear by chance.

## Connecting your findings to immunology (MHC class II and T-cell activation)

> **Q6.** Your results from Q5 should show an interesting pattern: very
> short random peptides almost always match something in the nr
> database, while as the peptides get longer they rapidly start looking
> “unique in nature”. It turns out that biology exploits exactly this
> transition.

The adaptive immune system needs to distinguish self from non-self
(e.g. a viral or bacterial protein). To do this, MHC class II molecules
on the surface of antigen-presenting cells (macrophages, dendritic
cells, B cells) bind short peptides derived from proteins that have been
taken up and degraded inside the cell, and display (present) these
peptides to CD4+ T helper cells. If a T-cell receptor recognizes the
displayed peptide as foreign, that T cell is activated and an immune
response against the invading pathogen begins.

A key biological observation is that MHC class II molecules
preferentially bind peptides that are a certain minimum length (peptides
shorter than this are not used for presentation).

In 3–6 sentences total and using your Q5 data and the reasoning from
Q5b, what do you think this minimum length is and why might it be a bad
design choice for the immune system to present very short peptides? \[3
pt\]

- Based on results from Q5, I would reason the minimum amino acid length
  that MHC Class II molecules bind to be 9aa, because that was the
  length at which most people in our class began to see a non-perfect
  match when searching the nr database. These molecules must bind with
  high specificity to correctly recognize its pathogenic target while
  also preventing an immune attack against self-antigens. Presenting
  short peptides will increase the likelihood of binding to
  self-antigens by random chance alone, resulting in an immune response
  against our own bodies. A length greater than or equal to 9aa would
  thus ensure a highly specific and non-random binding.
