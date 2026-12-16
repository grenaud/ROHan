# ROHan v1.0.9

A bug fix for 64-bit ARM (aarch64). On x86-64 nothing changes: heterozygosity and ROH estimates are the same as in v1.0.8.

## Fixed: wrong heterozygosity and no ROH called on aarch64

ROHan reads its pre-computed coverage tables (`preComputated/coverageprior/*.bin`) as raw `long double` values stored in the x86 80-bit extended format. On aarch64, `long double` is a 128-bit type, so the same bytes were read as garbage. The program ran and finished without an error, but on a test with a simulated 1 Mb ROH, theta was off and no ROH was called (0.00% of the genome called ROH, simulated 33.33%).

The tables are now decoded explicitly from their 80-bit layout, so the result does not depend on the platform's `long double`. With the fix, the same test passes all 20 checks on aarch64 (run under qemu).

On x86-64, all 2,500 values of the 50 tables decode to exactly the same bits as before, and the HMM calls (`.hmmp`, `.hmmrohl`) of a test run are byte-for-byte those of v1.0.8. The MCMC estimates vary slightly from run to run with the same seed, as they did before.

## Also

* No change to the command line, the output formats or the x86-64 results.

## Downloading

Two statically linked builds are attached. Unpack one and run `bin/rohan` from inside the unpacked directory:

* `rohan-v1.0.9-linux-x86_64.tar.gz`
* `rohan-v1.0.9-linux-aarch64.tar.gz` (new). It is cross-compiled; the 20-check test passes on it under qemu. It has not been run on ARM hardware.

```bash
tar xzf rohan-v1.0.9-linux-x86_64.tar.gz
cd rohan-v1.0.9-linux-x86_64
./bin/rohan --help
```

ROHan finds its deamination, error, base-frequency and pre-computed coverage files relative to the binary, so keep the directory intact rather than copying `bin/rohan` out on its own.

sha256:
```
7fe3f0fe3b98090629024ad84544c1ceae50a689b795c1c3d1be48ab28fd7043  rohan-v1.0.9-linux-x86_64.tar.gz
2881f83e27a93d2c62975c7fe74cbb5f02a44c4616ce1bf15107c066f696e411  rohan-v1.0.9-linux-aarch64.tar.gz
```

To build from source instead:

```bash
git pull
make
make test
```
