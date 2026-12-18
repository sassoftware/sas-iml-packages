/*
   hammersley: Generate a Hammersley point set with the source point ordering.
   Syntax: hammersley(numPts, dim); point count precedes the dimension.
   Inputs:
      numPts - Positive integer number of points.
      dim    - Positive integer number of coordinates; at most 1001
               when numPts > 1, due to the Halton prime-table limit.
   Output: numPts x d matrix in [0,1). The first coordinate is
           k/numPts for k=0,...,numPts-1; the remaining coordinates
           prepend a zero row to the first numPts-1 Halton rows,
           using the first dim-1 primes as bases.
   Depends: halton(), ValidQMCArgs()
*/
start hammersley(numPts, dim);
   if ^ValidQMCArgs(numPts, dim) then return(.);
   if numPts > 1 & dim > 1001 then return(.);

   points = j(numPts, dim, 0);
   points[ , 1] = T(0:(numPts - 1)) / numPts;
   if numPts > 1 & dim > 1 then do;
      y = halton(numPts - 1, dim - 1);
      if cmiss(y[1]) then return(.);
      points[2:numPts, 2:dim] = y;
   end;
   return(points);
finish;
store module=(hammersley);