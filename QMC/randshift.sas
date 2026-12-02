/* randShift: Apply a Cranley-Patterson random shift to an existing N x d point set.
   Input:
      X - N x d matrix of points in [0,1)^d.
   Output:
      N x d matrix obtained by shifting each row (mod 1) by a shared random draw u ~ U(0,1)^d.
      Each returned column is mod(X[,i] + u[i], 1). X is unchanged.
*/
start randShift(X);
   d = ncol(X);
   u = randfun(1 || d, "Uniform");
   /* Note: In SAS IML, the MOD function is not fuzzed. It is similar to 
      MODZ in Base SAS. Thus, mod(1, 1) returns 0, and it is not necessary to put in a 
      guard to ensure that the output is always in [0,1)^d */
   return( mod(X + u, 1) );
finish;
store module=(randShift);