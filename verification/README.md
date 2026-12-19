# Independent check of the finite search for Erdős #398

The [research note](https://github.com/JosiahPark/erdos-398/blob/46fdbb96086fdafd945cc8c0362d853c77523a45/Research_Note.pdf) tests positive integers through one billion. This independent check uses ordinary integer remainders and processes one prime at a time. It makes no assumption about the distribution of residues.

## Reproduce on macOS

From this directory with the Apple command line tools installed, run

```sh
clang++ -std=c++17 -O3 -fblocks audit.cpp -o audit
./audit > rerun.log
diff -u audit.log rerun.log
python3 check.py
```

The scan uses about 125 MB for a bit array. Keep assertions enabled. The four columns of audit.log are the one-based test number, modulus, number newly rejected, and number remaining. The final lines list all remaining indices. The Python check validates the prime list by trial division, the accounting, the first 12 published counts, and the three exact identities. It does not by itself repeat the full scan.

## Why the check works

For each prime p the program splits the interval into eight disjoint blocks. The cumulative product of the preceding blocks modulo p gives the starting factorial for each block. Each worker updates the factorial even at an index rejected earlier. The final factorial is checked against the product computed in a separate pass. The blocks occupy disjoint bytes in the rejection array.

A rejection requires Euler’s criterion to give −1 modulo p. Zero and one both pass. Products fit in unsigned 64-bit integers because all moduli are less than 2³⁰. The exponent fits in the 30 bits processed by powmod.

Once three indices remain, direct factorial identities verify them, so no further primes are needed. This is a computational check of a finite interval. It establishes no bound on solutions beyond that interval.
