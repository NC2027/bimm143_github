# Week8_Lab15
Nancy

# Working with your own computer in the cloud (Part 2)

## 1. AWS Information

To start a new instance we visit https://awsed.ucsd.edu/: - In
“Instances”, click on the checkbox and “connect” button (top right) -
copy the chmod and ssh information

    My AWS instance information is:
    - chmod 400 "bioinf_nancy.pem"
    - ssh -i "bioinf_nancy.pem" ubuntu@ec2-44-242-164-220.us-west-2.compute.amazonaws.com

- open new terminal and type:
- `whoami` (if nancycao = on your own computer)
- cd to where your `key.pem` file is (~/Documents)
- check cd worked with `pwd`
- in terminal, type `chmod 400 full_key_name.pem` (nothign will show up)
- then run `ssh` command
  `ssh -i "bioinf_nancy.pem" ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com`
  (should get a prompt)
- to check you are on the remote computer, type `whoami` (should say
  ubuntu)
- to leave the computer, type `exit` in terminal

## 2. Software Update

Copy and paste the following two commands into your AWS instance command
line to update the software list and then install NCBI BLAST+:

    sudo apt-get update
    sudo apt-get -y install ncbi-blast+

- apt-get command is used to find, install and upgrade software packages
  on Debian based Linux machines like the one you are using here
- sudo in-front of these commands gives us administrator (or in UNIX
  speak ‘superuser’) permissions to install packages that a normal user
  does not have. The name sudo stands for “superuser do” as the early
  versions of sudo were designed to run commands only as the superuser

## 3. Download Sequences

Let’s grab the mouse and zebrafish RefSeq protein data sets from NCBI,
and put them in a new directory that we will create called `work`. If
you’ve just logged in, you should be in your home area already, but if
you’re unsure, just run cd by itself and hit enter.

    cd
    mkdir work
    cd work

Now, we’ll use curl to download the files. On AWS terminal, run:

    curl -O https://ftp.ncbi.nlm.nih.gov/refseq/M_musculus/mRNA_Prot/mouse.1.protein.faa.gz

    curl -O https://ftp.ncbi.nlm.nih.gov/refseq/M_musculus/mRNA_Prot/mouse.2.protein.faa.gz

    curl -O https://ftp.ncbi.nlm.nih.gov/refseq/D_rerio/mRNA_Prot/zebrafish.1.protein.faa.gz

## 4. Inspect Sequences

All three files are FASTA protein files (that’s what the .faa suggests)
that are compressed with gzip (that’s what the .gz means).Should see
three files if you type `ls -l`. Files are compressed, indicated by
`.gz`, so uncompress them on AWS with `gunzip *.faa.gz`.

> **Q1.** What does the star character accomplish in gunzip \*.faa.gz
> command here? Ask Barry, or your class neighbor, if you are not sure!

The star character acts like a filler for whatever name comes before the
.faa.gz. It basically means you are unzipping any files that end with
.faa.gz.

Now let’s look at the first few sequences in one of the files
`head mouse.1.protein.faa` on AWS:

    >NP_001177947.1 keratin associated protein 22-2 [Mus musculus]
    MCYGNYFGGLGYGYGSLGYGYGGLGYGYGGLGYGYGGLGYGYGCGCGSRYAYSTYRPCCYGRLSGFY
    >NP_034603.2 sarcoplasmic reticulum histidine-rich calcium-binding protein precursor [Mus musculus]
    MGFQGPWLHTCLLWATVAILLVPPVVTQELRGAGLGLGNWNNNAGIPGSSEDLSTEFGHHIHRGYQGEKDRGHREEGEDF
    SREYGHRVQDHRYPGREVGEENVSEEVFRGHVRQLHGHREHDNEDLGDSAENHLPRQRSHSHEDEDGIVSSEYHRHVPRH
    AHHGHGEEDDDDDGGEEEERVDVMEDSDDNEHQVHGHQSHSKERDELHHAHSHRHQGHSDDDDDDGVSTEHGHQAHRYQD
    HEEEDDGDSDEDSHTHRVQGREDENDDEDGDSGEYRHHTQDHQGHNEEQDDDDDDDDDDEDKEDSTEHRHQTQGHRKEED
    EDESDEDDHHVSRHGRQGYEEEEDDDDDDGDDDSTEHVHQAHRHRDHEHKDDEDDSEEDYHHVPSHGRQSHQNEEEEDEA
    VSTEHWHQSPRHAHHDLGRESEEEVAVKYSHHVASHRPQGHNADREEDSLEEHMNEVPGHHHHRASRGDDEDISTEFGHK
    APSHRLQDQDERARQGHREPVQGEIAHQPLQPTGPSSRESRKEGDHSSQEGDEDPEQRQAHSEEEKEEEEEEEEEEEEEK

> **Q2.** How many sequences are in this mouse.1.protein.faa file? Hint:
> Try using grep to figure this out… `grep -c "^>" mouse.1.protein.faa`

There are 57055 sequences in mouse 1 protein file.

Let’s take the first two sequences and save them to a new file that we
will create called mm-first.fa. We’ll do this using output redirection
with ‘\>’, which says “take all the output and put it into this file
here.” `head -11 mouse.1.protein.faa > mm-first.fa`

> **Q3.** What happens if you run the above head command without the \>
> mm-first.fa part?

I get the first two protein sequences displayed in my AWS terminal.

> **Q4.** What happens if you were to use two ‘\>’ symbols (i.e. \>\>
> mm-first.fa)?

Using two `>` symbols adds the information to the mm-first.fa file.

Now let’s BLAST these two sequences against the entire zebrafish protein
data set. First, we need to tell BLAST that the zebrafish sequences are
(a) a database, and (b) a protein database. That’s done by calling
makeblastdb: `makeblastdb -in zebrafish.1.protein.faa -dbtype prot`

## 5. Running command line BLAST

Next, we call protein BLAST (blastp) to do the search: on AWS
`blastp -query mm-first.fa -db zebrafish.1.protein.faa`

To save it to a file instead of watching it go past on the screen, ask
BLAST to save the output to a file that we’ll name
mm-first.x.zebrafish.txt:
`blastp -query mm-first.fa -db zebrafish.1.protein.faa -out mm-first.x.zebrafish.txt`

and then you can ‘page’ through this file at your leisure by typing:
`less mm-first.x.zebrafish.txt` - (Type spacebar to move down, and q to
get out of paging mode.)

## 6. Running more BLAST jobs

Let’s do some more sequences (this one will take a little longer to
run): `head -497 mouse.1.protein.faa > mm-second.fa`

> **Q5.** How would you determine how many sequences are in the
> mm-second.fa file?

I would type `grep -c "^>" mm-second.fa`, which is 95.

Now run BLAST with this file as a query and the zebrafish database:
`blastp -query mm-second.fa -db zebrafish.1.protein.faa -out mm-second.x.zebrafish.txt`

This will compare roughly the first 80 sequences (you worked out the
exact number in Q5). You can look at the output file with:
`less mm-second.x.zebrafish.txt`

## 7. Producing a TSV output

Last, but not least, let’s generate a more machine-readable version of
these results:
`blastp -query mm-second.fa -db zebrafish.1.protein.faa -out mm-second.x.zebrafish.tsv -outfmt 6`

You can open the file with less mm-second.x.zebrafish.tsv to see how the
file looks.

## 8. Transfer your results back to your computer

To save retyping (and typos!) store the location of your key file and
the address of your instance in two shell variables, KEY and SERVER. Use
the name of YOUR key file and the address of YOUR instance here, just as
we did with our initial login:

I ran this in the terminal:

``` bash
KEY=~/Documents/bioinf_nancy.pem
SERVER=ubuntu@ec2-44-242-164-220.us-west-2.compute.amazonaws.com
```

To transfer the files, I then ran the following in my local computer
terminal: `scp -i $KEY $SERVER:~/work/mm-second.x.zebrafish.tsv .`

## 9. Analyze your results in R

Start a new quarto document and use it to read your TSV results
mm-second.x.zebrafish.tsv file into R.

``` r
res <- read.delim("mm-second.x.zebrafish.tsv", header=FALSE)

# Set the column names
colnames(res) <- c("qseqid", "sseqid", "pident",
                   "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart",
                   "send", "evalue", "bitscore")

head(res)
```

           qseqid         sseqid pident length mismatch gapopen qstart qend sstart
    1 NP_034603.2 XP_002663941.1 44.444     90       46       1    644  733    295
    2 NP_034603.2 XP_021335885.1 41.667     96       46       2    644  733    295
    3 NP_034603.2 XP_087079376.1 33.333     90       33       2    644  733    295
    4 NP_036084.2 XP_073785644.1 24.265    136       97       1     87  216     18
    5 NP_036084.2 NP_001032795.1 23.392    171      124       2     52  216     53
    6 NP_036084.2 NP_001032763.1 26.573    143       98       3     87  224     87
      send   evalue bitscore
    1  380 4.71e-20     94.4
    2  386 3.44e-18     88.6
    3  357 5.03e-11     66.2
    4  153 1.72e-07     50.4
    5  222 1.74e-07     51.6
    6  227 1.83e-06     48.5

> **Q6.** From reading your results into R how many alignments did we
> generate statistics for in total?

``` r
nrow(res)
```

    [1] 52447

> **Q7.** Using the ggplot2 package make a histogram of the `bitscore`
> values. What do you notice here? Recall that larger bitscores are
> better. What are the 6 number summary statistics of these bitscore
> values?

``` r
library(ggplot2)

ggplot(res) + 
  aes(x=bitscore) + 
  geom_histogram()
```

    `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](Week8_Lab15_files/figure-commonmark/unnamed-chunk-4-1.png)

``` r
summary(res$bitscore)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       26.2   184.0   225.0   223.3   266.0   897.0 

> **Q8.** From a new plot determine if there is a straightforward
> relationship between percent identity (pident) and bitscore (bitscore)
> for the alignments we generated (i.e. a plot of pident vs bitscore)?

``` r
ggplot(res) + 
  aes(x=pident, y=bitscore) + 
  geom_point()
```

![](Week8_Lab15_files/figure-commonmark/unnamed-chunk-5-1.png)

> **Q9.** Finally, generate the following plot with associated trend
> line?

``` r
ggplot(res) + 
  aes(x=pident*length, y=bitscore) + 
  geom_point(alpha = 0.05) + 
  geom_smooth(method = "lm", color = "red") +
  labs(x = "Percent Identity * Alignment Length", y = "Bitscore") 
```

    `geom_smooth()` using formula = 'y ~ x'

![](Week8_Lab15_files/figure-commonmark/unnamed-chunk-6-1.png)

> **Q10.** Can you generate a similar plot with `-log(evalue)` on the
> y-axis? Why do we typically work with -log values in this case? Note
> that an E-value of exactly 0 gives Inf here, so those points will be
> dropped from your plot.

For data spanning a large range of values, taking the log transforms the
data so we can better visualize potential trends.

``` r
ggplot(res) + 
  aes(x=pident*length, y=-log(evalue)) + 
  geom_point(alpha = 0.05) + 
  geom_smooth(method = "lm", color = "red") +
  labs(x = "Percent Identity * Alignment Length", y = "E-value") 
```

    `geom_smooth()` using formula = 'y ~ x'

    Warning: Removed 284 rows containing non-finite outside the scale range
    (`stat_smooth()`).

![](Week8_Lab15_files/figure-commonmark/unnamed-chunk-7-1.png)
