/* L2StarDiscrepancy: Computes the L2-star discrepancy for a set of points.

   Purpose:
   Quantifies how well a sequence is uniformly distributed within the unit
   hypercube [0,1)^d. Because QMC sequences are designed to be hyper-uniform,
   standard goodness-of-fit tests are often inappropriate. This metric directly
   evaluates the structural stratification of the point set. Lower values indicate
   better uniformity.

   Formula (Warnock's Formula):
   The analytical L2-star discrepancy is evaluated in O(N^2) time using:
   (D_N^{*(2)})^2 = 3^{-d} - (2^{1-d}/N) * Sum_{i=1 to N} Prod_{j=1 to d} (1 - x_{ij}^2)
                    + (1/N^2) * Sum_{i=1 to N} Sum_{k=1 to N} Prod_{j=1 to d} [1 - max(x_{ij}, x_{kj})]

   References:
   Warnock, T. T. (1972). "Computational investigations of low-discrepancy 
   point sets." In Applications of Number Theory to Numerical Analysis (pp. 319-343).
   Lemieux, C. (2009). Monte Carlo and Quasi-Monte Carlo Sampling, Springer, p. 183.
   
   Inputs:
      x - N x d matrix of points in [0,1)^d.
   Output:
      The L2-star discrepancy (scalar).
*/
start L2StarDiscrepancy(x);
   N = nrow(x);
   d = ncol(x);

   /* Term 1 */
   term1 = 3##(-d);

   /* Term 2: Vectorized product over columns */
   Y = 1 - x##2;
   term2 = (2##(1-d) / N) * sum( Y[,#] );  /* sum of product of each row */

   /* Term 3: N^2 pairwise comparisons */
   term3_sum = 0;
   do i = 1 to N;
      max_x = x <> x[i, ];
      Y = 1 - max_x;
      t3_prod = sum( Y[,#] );  /* sum of product of each row */
      term3_sum = term3_sum + sum(t3_prod);
   end;
   term3 = term3_sum / (N##2);

   L2_sq = term1 - term2 + term3;
   if L2_sq < 0 then return( 0 );
   return( sqrt(L2_sq) );
finish;
store module=(L2StarDiscrepancy);