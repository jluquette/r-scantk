R library of scantk (https://github.com/jluquette/scantk), the single-cell
somatic mutation caller that succeeds SCAN2. Load it with `library(scantk)`.
Before version 3.0.0 this package was called `scan2`; objects saved by it
(classes `SCAN2`, `summary.SCAN2`) are converted with `from_scan2()`.

Results that the scantk command-line tools store in a cell's CREV file are
read with `crev_refine()`, `crev_read()` and `crev_members()`:

```r
library(scantk)
r <- crev_refine("4643_neuron1.crev")   # manifest, calls, burden, summary
r$burden
```

The rest of the package holds the routines of the SCAN2 pipeline, which may
not be particularly useful apart from it.


# Major caveat
This package requires command line access to a Linux system. There are 2
reasons:

1. Custom tabix parsing to read in large files. This uses a command line
   `tabix` executable piped into the \*nix `cut` command. Sometimes tabix is
   replaced by a simple `gunzip -c` when no genomic region is given.
2. The bedtoolsr package: this is a wrapper around bedtools executables.

Mutation signature channels (SBS96, ID83) are not computed by this package:
the SCAN2 pipeline annotates them with the bcftools +mutsigs plugin
(https://github.com/jluquette/bcftools-mutsigs) and they are read from the
GATK tables.
