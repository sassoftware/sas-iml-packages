# Quasi-Random Sequences and Quasi-Monte Carlo (QMC)

## Overview

This repo contains SAS IML functions for the generation of quasi-random sequences. The primary use-case for these sequences is quasi-Monte Carlo, which involves generating a large quasi-random sample in [0,1) of size N. You can then randomly perturb that sequence B times and evaluate a function on each perturbed sample. The quantity 1/N \Sum f(x1, x2, ..., xn) is an estimate of the integral of f over [0,1)^n. The QMC estimate is the average of B of these estimates.

# IML Functions for Quasi-Random Sequences in Dimension d

- FAURE(N, d) : Generates an Nxd matrix of Faure points in [0,1)^d,
  including the initial all-zero row. N and d are positive scalar integers.
  The base b is always nextPrime(d), the smallest prime >= d.
  The current nextPrime utility supports dimensions through 1000.

- HALTON(N, d) : Generates an Nxd matrix of Halton points in [0,1)^d,
  where N and d are positive scalar integers and d <= 1000.
  The coordinate bases are the first d primes, chosen by FirstPrimes(d).
  Column j is the van der Corput sequence in the jth prime base,
  starting at 0, so the first row is all zeros.

- HAMMERSLEY(N, d) : Generates an Nxd Hammersley point set in [0,1)^d,
  where N and d are positive integers.
  Column 1 is the uniform grid {0, 1, ..., N-1} / N. For d > 1 and N > 1,
  columns 2 through d contain a zero row followed by the N-1 rows of
  HALTON(N - 1, d - 1), using the first d-1 primes as bases, so those
  columns are zero in both row 1 and row 2. For N > 1, d-1 must be
  at most 1000.

- SOBOL(N, d) : Generates an Nxd matrix of points in [0,1)^d,
  including an initial all-zero row. N is a positive integer.
  The current direction tables support 1 <= d <= 20.
  Points use ordinary binary-index order, not Gray-code order.
  For QMC computations, choose N = 2^m points and call SOBOL(N, d).

- KOROBOV(N, d) : Generates an Nxd matrix of points in [0,1)^d,
  including an initial all-zero row, for integer 1 <= d <= 100 and N >= 2.
  For 2 <= d <= 31 and N in {157, 313, 619, 1249, 2503, 5003, 10007, 20011},
  it uses Genz/L'Ecuyer prime-table Korobov multipliers. In one dimension,
  it returns the uniform grid k/N for k = 0, ..., N-1, subject to
  exact-integer safety limits. Other requests use Kuo's extensible CBC
  sequence with N <= 2^20 = 1048576. Powers of two give complete lattices;
  other supported sizes give sequence prefixes, and increasing N within the
  CBC branch preserves prior points. Unsupported requests return missing.
  For randomized QMC, apply independent random shifts to the point set and
  average the replicate integral estimates.

## Limitation of quasi-random sequences

The current public implementations have the following dimension limits.
These are implementation limits, not mathematical limits of the sequence families.

| Function | Maximum dimension | Limiting factor |
|---|---:|---|
| FAURE | 1000 | Input limit of nextPrime |
| HALTON | 1000 | FirstPrimes table |
| HAMMERSLEY | 1001 for N > 1 | Uses HALTON in d-1 coordinates |
| SOBOL | 20 | Direction-number initialization table |
| KOROBOV | 100 | Kuo CBC generator vector |

For HAMMERSLEY with N = 1, no prime bases are needed, so the table imposes
no dimension limit. KOROBOV's Genz/L'Ecuyer prime-table branch supports
dimensions through 31; dimensions 32 through 100 use CBC. CBC requests are
limited to N <= 2^20 = 1048576, and KOROBOV requires N >= 2.
All requests are also subject to numeric safety limits and available memory.

## MATLAB Source Programs

MATLAB programs from the book *Handbook of Monte Carlo Methods* by Kroese,
Taimre, and Botev (2011), Wiley Series in Prob and Stat.

The MATLAB programs were downloaded from the
[Handbook of Monte Carlo Methods repository](https://github.com/burakbayramli/books/tree/master/Handbook_of_Monte_Carlo_Methods_Taimre_Kroese).

The top-level IML functions deviate from the MATLAB calling syntax: they
take the number of points first and the dimension second, and return exactly
N rows. Some routines retain a `SeqName_KTB` version (for Kroese, Taimre,
and Botev) that preserves the MATLAB argument order. These versions can
also differ from the top-level functions in the number of points that they output.

## Related References

- [Monte Carlo course notes](https://people.smp.uq.edu.au/DirkKroese/mccourse.pdf)
- [Handbook quasi-Monte Carlo programs](https://people.smp.uq.edu.au/DirkKroese/montecarlohandbook/quasimc/)
- [Handbook errata](https://people.smp.uq.edu.au/DirkKroese/montecarlohandbook/errata.pdf)
