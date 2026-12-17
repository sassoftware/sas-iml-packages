# Quasi-Random Sequences and Quasi-Monte Carlo (QMC)

## Overview

This repo contains SAS IML functions for the generation of quasi-random sequences. The primary use-case for these sequences is quasi-Monte Carlo, which involves generating a large quasi-random sample in [0,1) of size N. You can then randomly perturb that sequence B times and evaluate a function on each perturbed sample. The quantity 1/N \Sum f(x1, x2, ..., xn) is an estimate of the integral of f over [0,1)^n. The QMC estimate is the average of B of these estimates.

# IML Functions for Quasi-Random Sequences in Dimension d

- FAURE_KTB(b, d, N) : Generates an (N+1)xd matrix where each row is a
  point in the d-dimensional hypercube. To get N points, pass in N-1 as the third argument.  In practice, choose b = nextPrime(d)
  for QMC computations.

- HALTON_KTB(bVec, N) : Generates an Nxd matrix of Halton points in [0,1)^d,
  where d is the number of elements in bVec. Column j is the base-bVec[j]
  van der Corput sequence starting at 0, so the first row is all zeros.
  Choose bVec to contain pairwise coprime integers >= 2, typically the
  first d primes (e.g., bVec=FirstPrimes(d)).

- HAMMERSLEY(N, bVec) : Generates an Nxd Hammersley point set in [0,1)^d,
  where N is a positive integer and d is the number of elements in bVec.
  Column 1 is the uniform grid {0, 1, ..., N-1} / N. For d > 1 and N > 1,
  columns 2 through d contain a zero row followed by the N-1 rows of
  HALTON_KTB(bVec[1:d-1], N - 1), so those columns are zero in both
  row 1 and row 2. Pass d integers (bVec[j] >= 2) in bVec to set the dimension d.
  The first d-1 bases should be pairwise coprime, and bVec[d] is unused.
  The argument order was changed inline; there is no HAMMERSLEY_KTB function.

- SOBOL_KTB(d, N) : Generates an (N+1)xd matrix of points in [0,1)^d,
  including an initial all-zero row. To get N points, pass N-1 as the
  second argument. The current direction tables support 1 <= d <= 20.
  Points use ordinary binary-index order, not Gray-code order.
  For QMC computations, choose N = 2^m points and call SOBOL_KTB(d, N-1).

- KOROBOV_KTB(d, N) : Generates an Nxd matrix of points in [0,1)^d,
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

## MATLAB Source Programs

MATLAB programs from the book *Handbook of Monte Carlo Methods* by Kroese,
Taimre, and Botev (2011), Wiley Series in Prob and Stat.

The MATLAB programs were downloaded from the
[Handbook of Monte Carlo Methods repository](https://github.com/burakbayramli/books/tree/master/Handbook_of_Monte_Carlo_Methods_Taimre_Kroese).

## Related References

- [Monte Carlo course notes](https://people.smp.uq.edu.au/DirkKroese/mccourse.pdf)
- [Handbook quasi-Monte Carlo programs](https://people.smp.uq.edu.au/DirkKroese/montecarlohandbook/quasimc/)
- [Handbook errata](https://people.smp.uq.edu.au/DirkKroese/montecarlohandbook/errata.pdf)
