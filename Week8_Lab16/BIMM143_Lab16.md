# BIMM143_Lab16
Nancy

In this class we will learn how to analyze sequencing data in the cloud
using AWS (Amazon Web Services).

To start a new instance we visit https://awsed.ucsd.edu/ and followed
the instructions from class15 (our last lab). - In “Instances”, click on
the checkbox and “connect” button (top right) - copy the chmod and ssh
information - open new terminal and type: - `whoami` (if nancycao = on
your own computer) - cd to where your `key.pem` file is (~/Documents) -
check cd worked with `pwd` - in terminal, type
`chmod 400 full_key_name.pem` - then run `ssh` command
`ssh -i "bioinf_nancy.pem" ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com` -
to check you are on the remote computer, type `whoami` (should say
ubuntu) - to leave the computer, type `exit` in terminal

> **Q1.** Can I build and connect to a AWS instance?

The connection instructions from the AWS webpage:

    chmod 400 "bioinf_nancy.pem"
    ssh -i "bioinf_nancy.pem" ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com

I will save the KEY and SERVER address as variables for further use:

``` bash
KEY=~/Documents/bioinf_nancy.pem
SERVER=ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com
  
echo $KEY $SERVER
```

    /Users/nancycao/Documents/bioinf_nancy.pem ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com

ssh -i \$KEY \$SERVER

> **Q2.** Can we transfer a file from our new AWS computer back to my
> laptop?

In a new terminal on my laptop, I will: - first `cd` to where keyfile
is - check `cd` worked wtih `pwd` - then run the `scp` connection
command:
`scp -i "bioinf_nancy.pem" ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com:text.md .` -
command is in the format, `scp -i $KEY $SERVER:remote_file local_file`

> **Q3.** Can I copy or transfer a local file to my remote AWS instance?

Create a file on your local laptop and place in same folder as your
`keyfile.pem` (this is critical) Go to where the file is
`cd ~/Documents` Then check the dileis there with `ls file` Now I can
`scp` to the remote machine:

scp -i \$KEY local.md \$SERVER:.
`scp -i "bioinf_nancy.pem" local.md ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com:.`

> **Q4.** Can I transfer a local file to my remote AWS instance and name
> it torture.md?

run
`scp -i "bioinf_nancy.pem" local.md ubuntu@ec2-35-87-90-180.us-west-2.compute.amazonaws.com:toture.md`

!!! Stop the Instance when done (to prevent being charged) - login to
AWS through the edu link - checkbox the instance that is running - click
“instance state” and stop instance

## GitHub CoPilot Play

``` r
# Make a vector x with 1:5
x <- 1:5

# Add 10 to x
x <- x + 10
```

Plot x

``` r
plot(x)
```

![](BIMM143_Lab16_files/figure-commonmark/unnamed-chunk-3-1.png)

``` r
# q: what is the definition of variance?
```

q: what is the definition of variance?

copilot: variance is a statistical measure that represents the degree of
spread or dispersion of a set of values. It quantifies how much the
values in a dataset differ from the mean (average) of that dataset. A
higher variance indicates that the data points are more spread out from
the mean, while a lower variance indicates that they are closer to the
mean. Variance is calculated as the average of the squared differences
between each data point and the mean.

## Practice: Calculate GC content with Copilot.

> **Q.** Write an R function called `gc_content()` with the help of
> GitHub Copilot.

First make a test nucleotide sequence where I know what the answer
should be?

``` r
s1 <- "ATGC" # answer should be 50%
```

Now we can write the function `gc_content()` to calculate the GC content
of a given nucleotide sequence.

``` r
gc_content <- function(sequence) {
  # Convert the sequence to uppercase to ensure consistency
  sequence <- toupper(sequence)
  
  # Count the number of G and C nucleotides
  g_count <- sum(strsplit(sequence, NULL)[[1]] == "G")
  c_count <- sum(strsplit(sequence, NULL)[[1]] == "C")
  
  # Calculate the total length of the sequence
  total_length <- nchar(sequence)
  
  # Calculate GC content as a percentage
  gc_percentage <- ((g_count + c_count) / total_length) * 100
  
  return(gc_percentage)
}
```

Test `gc_content()` with our manually made test sequence `s1`:

``` r
gc_content(s1) # should return 50
```

    [1] 50

Let’s make another test sequence `s2` that is 30 characters long with a
known GC content of 40%:

``` r
s2 <- "ATGCGATCGATCGATCGATCGATCGATCGT" # 12 G/C out of 30, so 40%
nchar(s2)
```

    [1] 30

If we tell AI to generate a unique watch based on our favourite show,
you’ll notice that all images generated are at 10:10 because the model
is trained on regression to the mean.
