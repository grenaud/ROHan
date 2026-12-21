# ROHan v1.1.0

ROHan can now infer `--rohmu` from the data, and estimating the local rates of heterozygosity is much faster. This version also **corrects the genome-wide theta** in the summary, see below if you used v1.0.1 to v1.0.9.

## Fixed: the genome-wide theta in the summary was too low

In v1.0.1 to v1.0.9, the main value of "Genome-wide theta outside ROH" and "Genome-wide theta inc. ROH" in `[output prefix].summary.txt` was computed from the lower bounds of the HMM runs rather than from their averages. It was 2 to 2.5% too low on three genomes from the 1000 Genomes Project, and 10 to 16% too low on small simulated data sets. The intervals reported next to it, the local estimates and the ROHs were not affected.

You do not have to re-run everything to correct it: re-run this version with `--hmm` and the same output prefix. It reuses the local estimates (`.hEst.gz`) and takes seconds. This overwrites the summary and the plots.

## New: `--rohmu auto`

`--rohmu` is the rate of heterozygosity expected inside of ROHs. Until now, you had to find a suitable value by re-running the HMM. With `--rohmu auto`, it is inferred from your data. The value used is written in the summary.

The default remains 1e-5. If the diversity of your sample is low or varies a lot along the genome, `--rohmu auto` can report ROHs which are not: this happened on 1 of the 3 real genomes we tested. The summary then warned that the highest rate allowed was reached. See the FAQ in the README.

## Faster

| | v1.0.9 | v1.1.0 |
|---|---|---|
| Chr. 21, modern, 6X (HG02891), 18 threads | 420 s | 7.7 s |
| Chr. 21, ancient, 19X (Loschbour), 18 threads | 548 s | 20.6 s |
| HMM on a whole human genome | 21 min | 15 s |

The model is the same. The reads of a window are processed once instead of at every step of the search. On the windows we compared, the local estimates are within 0.2 standard errors of those of v1.0.9, and they no longer vary from one run to the next. For the same local estimates and seed, the HMM gives the same results as v1.0.9.

## Also fixed

* The percentages of segments in ROH, not in ROH and unclassified could divide the bases of one HMM run by the total of another, and could be `-nan`. Each run now uses its own total, and the percentage is `NA` if nothing was classified.
* Windows with reads that say nothing about the rate, for instance if they all have a mapping quality of 0, are now reported as `NA`, as windows without data were, and not used by the HMM.
* `testData/`: the two demonstrations usually stopped with "No data was found", as they looked for data on chromosomes which are not in the BAM files. The damage profile of the Loschbour sample was also computed with the wrong base quality cutoff.

If you have an old copy of ROHan, `bam2prof/` may be out of date and stop with "need to specify mode". Delete this directory and run `make`.

## Downloading

Two statically linked builds are attached. Unpack one and run `bin/rohan` from inside the unpacked directory:

* `rohan-v1.1.0-linux-x86_64.tar.gz`
* `rohan-v1.1.0-linux-aarch64.tar.gz`. It is cross-compiled; the tests pass on it under qemu. It has not been run on ARM hardware.

```bash
tar xzf rohan-v1.1.0-linux-x86_64.tar.gz
cd rohan-v1.1.0-linux-x86_64
./bin/rohan --help
```

ROHan finds its deamination, error, base-frequency and pre-computed coverage files relative to the binary, so keep the directory intact rather than copying `bin/rohan` out on its own.

sha256:
```
7cfcb45f837c0541f45a1775ecee893298094ea9599277ef20d1b899801f052e  rohan-v1.1.0-linux-x86_64.tar.gz
fc9233150c4068c3e293f1e0c45395b62861376757cfc16afbb3451361c8645c  rohan-v1.1.0-linux-aarch64.tar.gz
```

To build from source instead:

```bash
git pull
make
make test
```
