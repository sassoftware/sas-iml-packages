/*
   faure_KTB: Generate a Faure low-discrepancy sequence using Pascal transforms.
   Inputs:
      base   - Prime integer >= 2 and >= dim.  In practice, choose
               base = "NextPrime(dim)", which is the smallest prime
               greater than or equal to dim.
      dim    - Positive integer number of coordinates.
      numPts - Positive integer final sequence index, not the row count.
   Output: (numPts+1) x dim matrix in [0,1), containing sequence
           indices 0 through numPts, including the initial all-zero row.
   Depends: cbe()
*/
/* vectorized version */
start faure_KTB(base, dim, numPts);
   /* 1. Base-b digit matrix.
      cbe() puts the most significant coefficients on the left, unlike the
      least-significant-first internal digits in the MATLAB faure() from
      the Handbook of Monte Carlo Methods. The Pascal transform and weights
      below are reordered to preserve the Handbook's sequence points.
   */
   digits = cbe(T(0:numPts), base);
   if cmiss(digits[1]) then return(.);
   numDigits = ncol(digits);

   /* 2. Pascal transform aligned with cbe column order */
   idx = j(numDigits, numDigits);
   r = row(idx);
   c = col(idx);
   lowerMask = (r >= c);
   transform = lowerMask # mod(comb(r - 1, lowerMask # (c - 1)), base);
   reverse = numDigits:1;
   transform = transform[reverse, reverse];

   /* 3. Column vector of weights */
   weights = T(1 / (base ## (numDigits:1)));

   points = j(numPts + 1, dim, 0);
   points[ , 1] = digits * weights;
   do dimIdx = 2 to dim;
      digits = mod(digits * transform, base);
      points[ , dimIdx] = digits * weights;
   end;

   return(points);
finish;

store module=(faure_KTB);