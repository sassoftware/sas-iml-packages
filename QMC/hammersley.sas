/*
   hammersley: Generate a Hammersley point set with the source point ordering.
   Syntax: hammersley(numPts, bases); point count precedes the base vector.
   Inputs:
      numPts - Positive integer number of points.
      bases     - Nonempty vector of integer bases >= 2; its length is the
                  dim d. Only the first d-1 bases are used and should
                  be pairwise coprime; the final base is ignored.
   Output: numPts x d matrix in [0,1). The first coordinate is
           k/numPts for k=0,...,numPts-1; the remaining coordinates
           prepend a zero row to the first numPts-1 Halton rows.
   Depends: halton_KTB()
*/
start hammersley(numPts, bases);
   dim = nrow(bases) * ncol(bases);
   points = j(numPts, dim, 0);
   points[ , 1] = T(0:(numPts - 1)) / numPts;
   if numPts > 1 & dim > 1 then
      points[2:numPts, 2:dim] = halton_KTB(bases[1:(dim - 1)], numPts - 1);
   return(points);
finish;
store module=(hammersley);