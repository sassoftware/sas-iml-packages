/*
   halton_KTB: Generate a multidimensional Halton sequence.
   Inputs:
      bases     - Nonempty vector of integer bases >= 2;
                  Use pairwise coprime bases, typically the first d prime numbers.
      numPts - Positive integer number of points.
   Output: numPts x d matrix in [0,1), where d is the number of bases.
           Each column is a van der Corput sequence; the first row is zero.
   Depends: vdc()
*/
start halton_KTB(bases, numPts);
   dim = nrow(bases) * ncol(bases);
   points = j(numPts, dim, 0);
   do i = 1 to dim;
      points[ ,i] = vdc(bases[i], numPts);
   end;
   return(points);
finish;

/*----------------------------------------------------------------------
  halton: Generate a Halton sequence in [0,1)^d.
  Inputs:
     numPts - Positive integer number of points (rows).
     dim    - Positive integer dimension (columns), at most 1000.
  Uses FirstPrimes(dim) as the coordinate bases.
  The dimension limit comes from the FirstPrimes table.
  Output: numPts x dim matrix in [0,1) with initial all-zero row.
  Depends: halton_KTB, FirstPrimes, ValidQMCArgs
  ----------------------------------------------------------------------*/
start halton(numPts, dim);
   if ^ValidQMCArgs(numPts, dim) then return(.);

   bases = FirstPrimes(dim);
   if cmiss(bases) then return(.);
   return( halton_KTB(bases, numPts) );
finish;

store module=(halton_KTB halton);
