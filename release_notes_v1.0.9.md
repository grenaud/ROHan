# ROHan v1.0.9

A bug fix for 64-bit ARM (aarch64). On x86-64 nothing changes: heterozygosity and ROH estimates are the same as in v1.0.8.

## Fixed: wrong heterozygosity and no ROH called on aarch64

ROHan reads its pre-computed coverage tables (`preComputated/coverageprior/*.bin`) as raw `long double` values stored in the x86 80-bit extended format. On aarch64, `long double` is a 128-bit type, so the same bytes were read as garbage. The program ran and finished without an error, but on a test with a simulated 1 Mb ROH, theta was off and no ROH was called (0.00% of the genome called ROH, simulated 33.33%).

The tables are now decoded explicitly from their 80-bit layout, so the result does not depend on the platform's `long double`. With the fix, the same test passes all 20 checks on aarch64 (run under qemu).

On x86-64, all 2,500 values of the 50 tables decode to exactly the same bits as before, and the HMM calls (`.hmmp`, `.hmmrohl`) of a test run are byte-for-byte those of v1.0.8. The MCMC estimates vary slightly from run to run with the same seed, as they did before.

## Also

* No change to the command line, the output formats or the x86-64 results.
