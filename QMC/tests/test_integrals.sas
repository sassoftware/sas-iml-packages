proc iml;
%include "../vdc.sas";
%include "../halton.sas";
%include "../hammersley.sas";
%include "../faure.sas";
%include "../sobol.sas";
%include "../sobmat.sas";
%include "../cbe.sas";
%include "../korobov.sas";
%include "../convertbase.sas";
%include "../randshift.sas";
%include "check_test.sas";
quit;

proc iml;
/*----------------------------------------------------------------------
  1. Test Integrands: Each accepts a 1 x d row vector x and returns scalar
  ----------------------------------------------------------------------*/

/* #1: Sobol' g-function (Sobol, 1990)
   c holds weights a_j >= 0; exact integral = 1 */
start f_sobolG(x, c, u);
   return( prod( (abs(4*x - 2) + c) / (1 + c) ) );
finish;

/* #2: Genz Oscillatory (Genz, 1984) 
   Smooth, periodic sign changes */
start f_oscillatory(x, c, u);
   twopi = 2 * constant('pi');
   return( cos(twopi * u[1] + x * T(c)) );
finish;

/* #3: Genz Product Peak 
   Smooth, sharp interior spike at u */
start f_prodPeak(x, c, u);
   return( prod( 1 / (c##(-2) + (x - u)##2) ) );
finish;

/* #4: Genz Corner Peak 
   Smooth, steep boundary peak at 0 */
start f_cornerPeak(x, c, u);
   d = ncol(x);
   return( (1 + x * T(c)) ## (-(d + 1)) );
finish;

/* #5: Genz Gaussian 
  smooth separable bell peak at u */
start f_gaussian(x, c, u);
   return( exp( -sum( (c # (x - u))##2 ) ) );
finish;

/* #6: Genz Continuous (C^0) 
   Non-differentiable creases along x_j = u_j */
start f_continuous(x, c, u);
   return( exp( -sum( c # abs(x - u) ) ) );
finish;

/*----------------------------------------------------------------------
  2. Reference Integrals on [0,1]^d
  ----------------------------------------------------------------------*/
%if %sysevalf(&sysver = 9.4) %then %do;
   /* Define EXPM1 to evaluate y=exp(x)-1 accurately when x is near 0.
      If x=10##k, a naive calculation of exp(x)-1 loses about k digits of accuracy */
   start expm1(x);
      if abs(x) > 1E-5 then return( exp(x)-1.0 );
      /* use Taylor series expansion near x=0 */
      return( x + x##2/2 + x##3/6 + x##4/24 + x##5/120 + x##6/720 );
   finish;
%end;

/* Log Laplace integrand for tau > 0 and nonnegative coefficients. */
start cornerPeakLogIntegrand(tau) global(g_cornerC);
   d = ncol(g_cornerC);
   z = g_cornerC * tau;
   isSmall = (z < 1E-4);
   zSafe = choose(isSmall, 1, z);
   s = choose(isSmall, z, 0);
   small = -s/2 + s##2/24 - s##4/2880;
   large = log(-expm1(-zSafe)) - log(zSafe);
   logTerms = choose(isSmall, small, large);

   logVal = -tau + d*log(tau) - lgamma(d + 1) + sum(logTerms);
   return(logVal);
finish;

start cornerPeakIntegrand(tau) global(g_cornerLogScale);
   if tau <= 0 then return(0);
   return(exp(cornerPeakLogIntegrand(tau) - g_cornerLogScale));
finish;

start exactIntegral(funcName, c, u) global(g_cornerC, g_cornerLogScale);
   d = ncol(c);
   if funcName = "f_sobolG" then
      return(1);

   if funcName = "f_oscillatory" then do;
      twopi = 2 * constant('pi');
      halfC = c / 2;
      return( cos(twopi * u[1] + sum(halfC)) * prod(sin(halfC) / halfC) );
   end;

   if funcName = "f_prodPeak" then
      return( prod( c # (atan(c # (1 - u)) + atan(c # u)) ) );

   if funcName = "f_cornerPeak" then do;
      if any(c < 0) then return(.);
      g_cornerC = rowvec(c);
      sumC = sum(g_cornerC);
      peak = d;
      if sumC > 0 then peak = max(1E-3, d * log1px(sumC) / sumC);
      /* Scaling preserves relative accuracy when the integral is very small. */
      g_cornerLogScale = cornerPeakLogIntegrand(peak);
      call quad(val, "cornerPeakIntegrand", {0 .P}) peak=peak eps=1E-12;
      return(exp(log(val) + g_cornerLogScale));
   end;

   if funcName = "f_gaussian" then do;
      rtpi = sqrt(constant('pi'));
      terms = (rtpi / (2 * c)) # (erf(c # (1 - u)) + erf(c # u));
      return( prod(terms) );
   end;

   if funcName = "f_continuous" then do;
      terms = (2 - exp(-c # u) - exp(-c # (1 - u))) / c;
      return( prod(terms) );
   end;

   return(.);
finish;

/*----------------------------------------------------------------------
  3. Quadrature Wrapper: Loops over rows of an M x d point matrix
  ----------------------------------------------------------------------*/
start evalIntegrand(funcName, x, c, u);
   if funcName = "f_sobolG"      then return( f_sobolG(x, c, u) );
   if funcName = "f_oscillatory" then return( f_oscillatory(x, c, u) );
   if funcName = "f_prodPeak"    then return( f_prodPeak(x, c, u) );
   if funcName = "f_cornerPeak"  then return( f_cornerPeak(x, c, u) );
   if funcName = "f_gaussian"    then return( f_gaussian(x, c, u) );
   if funcName = "f_continuous"  then return( f_continuous(x, c, u) );
   return(.);
finish;

/*
   qmcQuadRow: Estimate integral on [0,1]^d from an M x d QMC point set.
   Inputs:
      funcName - Name of integrand module.
      pts      - M x d matrix of quasi-random points in [0,1]^d.
      c, u     - 1 x d parameter row vectors.
   Output: Scalar QMC integral estimate (sample mean of f(pts[i, ])).
*/
start qmcQuadRow(funcName, pts, c, u);
   M = nrow(pts);
   fVals = j(M, 1, .);
   do i = 1 to M;
      fVals[i] = evalIntegrand(funcName, pts[i, ], c, u);
   end;
   return( mean(fVals) );
finish;
store module=_all_;
quit;

proc iml;
load module=_all_;
/* Equal coefficients a give I = product(1/(1+k*a)), k=1,...,d. */
maxCornerReferenceErr = 0;
do d = 1 to 100;
   a = 0 || 1E-10 || (0.925/d) || 1;
   do aIdx = 1 to 4;
      coeff = j(1, d, a[aIdx]);
      expected = exp(-sum(log1px((1:d)*a[aIdx])));
      actual = exactIntegral("f_cornerPeak", coeff, .);
      run check_test("Corner Peak QUAD: nonmissing reference", any(cmiss(actual)), 0, 0);
      maxCornerReferenceErr = max(maxCornerReferenceErr, abs(actual/expected - 1));
   end;
end;
run check_test("Corner Peak QUAD: equal-coefficient references, d=1..100",
               maxCornerReferenceErr, 0, 1E-10);

coeff = {0 1};
run check_test("Corner Peak QUAD: mixed zero and positive coefficients",
               exactIntegral("f_cornerPeak", coeff, .), 0.375, 1E-12);
run check_test("Corner Peak QUAD: integrand at tau=0",
               cornerPeakIntegrand(0), 0, 0);
run check_test("Corner Peak QUAD: integrand at negative tau",
               cornerPeakIntegrand(-1), 0, 0);
run check_test("Corner Peak QUAD: rejects negative coefficients",
               exactIntegral("f_cornerPeak", {1 -0.1}, .), ., 0);

largeDims = {1 10 20 40};
maxLargeCornerReferenceErr = 0;
do dIdx = 1 to ncol(largeDims);
   d = largeDims[dIdx];
   coeff = j(1, d, 1E6);
   expected = exp(-sum(log1px((1:d)*1E6)));
   actual = exactIntegral("f_cornerPeak", coeff, .);
   run check_test("Corner Peak QUAD: nonmissing large-coefficient reference",
                  any(cmiss(actual)), 0, 0);
   maxLargeCornerReferenceErr = max(maxLargeCornerReferenceErr, abs(actual/expected - 1));
end;
run check_test("Corner Peak QUAD: large coefficients with clamped peak",
               maxLargeCornerReferenceErr, 0, 1E-10);

coeff = {0.25 0.5 0.75};
V = cbe(0:7, 2);
signs = (-1)##V[, +];
vertexVal = sum(signs / (1 + V*T(coeff))) / (gamma(4)*prod(coeff));
run check_test("Corner Peak QUAD: well-conditioned 3D vertex-sum cross-check",
               exactIntegral("f_cornerPeak", coeff, .), vertexVal, 1E-12);

/* Independent 70-digit vertex sum for the original cancellation-sensitive case. */
coeff = {
   0.06993648058525 0.0330490628589  0.06990916697559 0.06797046520654 0.06021125987305
   0.00800854832529 0.06382934822023 0.02426516969259 0.05989711333628 0.04010362006681
   0.03373834920553 0.06545941161931 0.06923419275146 0.00938009822456 0.01918169030207
   0.01689616380699 0.0709579801723  0.04539067970797 0.03886410500781 0.05871709406138
};
expected = 0.00055523097577410168775;
actual = exactIntegral("f_cornerPeak", coeff, .);
run check_test("Corner Peak QUAD: high-precision nonuniform 20D reference",
               abs(actual/expected - 1), 0, 1E-11);
quit;


proc iml;
load module=_all_;
/*----------------------------------------------------------------------
  4. Benchmark Driver: Compare Halton vs. Sobol across d in {2,3,5,10,20}
  ----------------------------------------------------------------------*/
primes20 = FirstPrimes(20);
dims = {2, 3, 5, 10, 20};
M = 4096; /* Power of 2 so Sobol forms an exact (t, 12, d)-net */

funcs = {"f_sobolG", "f_oscillatory", "f_prodPeak",
         "f_cornerPeak", "f_gaussian", "f_continuous"};
/* Standard Genz difficulty normalization totals b_k */
difficulty = {1.0, 4.5, 3.625, 0.925, 3.515, 10.2};

call randseed(202611);
summary = j(nrow(dims) * nrow(funcs), 7, .);
rowIdx = 0;

do dIdx = 1 to nrow(dims);
   d = dims[dIdx];
   ptsHalton = halton(primes20[1:d], M);
   ptsSobol  = sobol(d, M - 1); /* M points: indices 0 .. M-1 */

   uBase = randfun(1 || d, "Uniform");
   cBase = randfun(1 || d, "Uniform");

   do fIdx = 1 to nrow(funcs);
      rowIdx = rowIdx + 1;
      fname = funcs[fIdx];

      if fname = "f_sobolG" then
         c = 0:(d - 1); /* Increasing weights a_j = j - 1 */
      else if fname = "f_gaussian" then
         c = cBase * (difficulty[fIdx] / sqrt(ssq(cBase)));
      else
         c = cBase * (difficulty[fIdx] / sum(cBase));

      exactVal  = exactIntegral(fname, c, uBase);
      estHalton = qmcQuadRow(fname, ptsHalton, c, uBase);
      estSobol  = qmcQuadRow(fname, ptsSobol,  c, uBase);

      relErrH = abs(estHalton - exactVal) / abs(exactVal);
      relErrS = abs(estSobol  - exactVal) / abs(exactVal);

      summary[rowIdx, ] = d || fIdx || exactVal || estHalton || estSobol || relErrH || relErrS;
   end;
end;

/*******************************************************************/
/* OPTIONAL: Print out the table that contains the relative errors */
/*
cnames = {"d" "FuncID" "Exact" "Halton_Est" "Sobol_Est" "Halton_RelErr" "Sobol_RelErr"};
print summary[colname=cnames format=BESTD10.];
*/

/* 1. Exact zero error for 2D Sobol on Sobol' g-function when M is a power of 2 */
idx2D_G = loc(summary[ , 1] = 2 & summary[ , 2] = 1);
run check_test("qmcQuadRow: 2D Sobol exact on Sobol g-function",
               summary[idx2D_G, 7], 0, 1e-14);

/* 2. All interior integrands (FuncID ^= 4) achieve < 2% relative error across all d */
idxInterior = loc(summary[ , 2] ^= 4);
maxInteriorErr = max(summary[idxInterior, 6:7]);
run check_test("qmcQuadRow: < 2% relative error on all non-corner integrands",
               (maxInteriorErr < 0.02), 1, 0);

/* 3. At d = 20, Sobol beats Halton across all 6 integrand families */
idx20D = loc(summary[ , 1] = 20);
sobolWins20D = all(summary[idx20D, 7] < summary[idx20D, 6]);
run check_test("qmcQuadRow: Sobol beats Halton on all 6 families at d=20",
               sobolWins20D, 1, 0);

/* Corner Peak accuracy is checked with independent shifts in Section 6. */

QUIT;

proc iml;
load module=_all_;
/*----------------------------------------------------------------------
  5. Benchmark Driver: Kuo CBC (M=4096) vs. Genz prime table (M=5003)
  ----------------------------------------------------------------------*/
dims = {2, 3, 5, 10, 20};
funcs = {"f_sobolG", "f_oscillatory", "f_prodPeak",
         "f_cornerPeak", "f_gaussian", "f_continuous"};
difficulty = {1.0, 4.5, 3.625, 0.925, 3.515, 10.2};

call randseed(202611);
summaryKorobov = j(nrow(dims) * nrow(funcs), 7, .);
rowIdx = 0;

do dIdx = 1 to nrow(dims);
   d = dims[dIdx];
   ptsKuo  = korobovLattice(d, 4096);
   ptsGenz = korobovLattice(d, 5003);

   uBase = randfun(1 || d, "Uniform");
   cBase = randfun(1 || d, "Uniform");

   do fIdx = 1 to nrow(funcs);
      rowIdx = rowIdx + 1;
      fname = funcs[fIdx];

      if fname = "f_sobolG" then
         c = 0:(d - 1);
      else if fname = "f_gaussian" then
         c = cBase * (difficulty[fIdx] / sqrt(ssq(cBase)));
      else
         c = cBase * (difficulty[fIdx] / sum(cBase));

      exactVal = exactIntegral(fname, c, uBase);
      estKuo   = qmcQuadRow(fname, ptsKuo,  c, uBase);
      estGenz  = qmcQuadRow(fname, ptsGenz, c, uBase);
      relErrK = abs(estKuo  - exactVal) / abs(exactVal);
      relErrG = abs(estGenz - exactVal) / abs(exactVal);

      summaryKorobov[rowIdx, ] = d || fIdx || exactVal || estKuo || estGenz || relErrK || relErrG;
   end;
end;

/* OPTIONAL: Print the Korobov estimates and relative errors. */
/*
knames = {"d" "FuncID" "Exact" "Kuo4096_Est" "Genz5003_Est" "Kuo_RelErr" "Genz_RelErr"};
print summaryKorobov[colname=knames format=BESTD10.];
*/

run check_test("qmcQuadRow: Korobov benchmark estimates and errors are nonmissing",
               any(cmiss(summaryKorobov)), 0, 0);
idxInteriorK = loc(summaryKorobov[, 2] ^= 4);
maxInteriorKuo = max(summaryKorobov[idxInteriorK, 6]);
maxInteriorGenz = max(summaryKorobov[idxInteriorK, 7]);
run check_test("qmcQuadRow: Kuo M=4096 < 2% relative error on non-corner integrands",
               (maxInteriorKuo < 0.02), 1, 0);
run check_test("qmcQuadRow: Genz M=5003 < 2% relative error on non-corner integrands",
               (maxInteriorGenz < 0.02), 1, 0);

/* Corner Peak accuracy is checked with independent shifts in Section 6. */
quit;

/* test Halton and randomly shifted Halton sequences:
   Test A: Unbiasedness and Coverage of the True Integral
     Because each Cranley-Patterson shift u^(k) ~ U(0,1)^d makes every shifted
     point marginally uniform on [0,1)^d, each replicate estimate I_k is an
     unbiased estimator of the true integral I. Across B independent replicates,
     the studentized error (meanB - I) / (sdB / sqrt(B)) follows approximately a
     t_{B-1} distribution. We use the 99% critical value (alpha = 0.01) rather
     than 95% so that a valid implementation does not fail spuriously from a 1-in-20
     random fluctuation while still catching any systematic shift or wrapping bias.
     
   Test B: Consistency Between Unshifted Estimate I0 and Shifted Replicates
     The deterministic estimate I0 is a single N-point QMC evaluation, so its
     discrepancy from the ensemble mean meanB scales with the single-replicate
     standard deviation sdB, NOT the B-replicate standard error sdB / sqrt(B).
     Comparing |I0 - meanB| against sdB / sqrt(B) would wrongly penalize I0 for
     not averaging over B shifts and fail roughly half the time by chance.
     Checking |I0 - meanB| <= 3 * sdB confirms that the unshifted point set sits
     within the natural spread of its Cranley-Patterson shifts (assuming no
     boundary singularity at the origin).

   Test C: Variance Reduction Relative to Crude Monte Carlo
     A subtle bug in randShift could still
     produce unbiased estimates and pass Tests A and B, but would destroy QMC
     stratification and degrade into crude Monte Carlo. For N independent uniform
     draws, the sample mean has standard deviation sigma_f / sqrt(N), where
     sigma_f is the standard deviation of f(X) across the hypercube. Requiring the
     RQMC replicate standard deviation sdB to be less than 25% of sigma_f / sqrt(N)
     proves that Cranley-Patterson shifting preserves the low-discrepancy coupling
     between points.
*/

proc iml;
load module=_all_;

/* Validate RQMC (randShift + Halton) on 5D Genz Gaussian (FuncID = 5) */
call randseed(202612);
primes5 = {2 3 5 7 11};
d = 5;
N = 2000;
B = 10;

uBase = randfun(1 || d, "Uniform");
cBase = randfun(1 || d, "Uniform");
c = cBase * (3.515 / sqrt(ssq(cBase))); /* Genz Gaussian normalization */

exactVal = exactIntegral("f_gaussian", c, uBase);

/* 1. Unshifted Halton estimate */
pts0 = halton(primes5, N);
I0 = qmcQuadRow("f_gaussian", pts0, c, uBase);

/* 2. B independent Cranley-Patterson shifted estimates */
estB = j(B, 1, .);
do i = 1 to B;
   ptsShift = randShift(pts0);
   estB[i] = qmcQuadRow("f_gaussian", ptsShift, c, uBase);
end;

meanB = mean(estB);
sdB   = std(estB);
seB   = sdB / sqrt(B);

/* Test A: Unbiasedness and Coverage of the True Integral */
tCrit = quantile("T", 0.995, B - 1);
inCI = (abs(meanB - exactVal) <= tCrit * seB);
run check_test("RQMC Halton: true integral inside 99% t-CI", inCI, 1, 0);

/* Test B: Consistency Between Unshifted Estimate I0 and Shifted Replicates */
agreesWithI0 = (abs(I0 - meanB) <= 3 * sdB);
run check_test("RQMC Halton: unshifted I0 consistent with shifted spread", agreesWithI0, 1, 0);

/* Test C: Variance Reduction Relative to Crude Monte Carlo */
fVals = j(N, 1, .);
pts1 = randShift(pts0);
do i = 1 to N;
   fVals[i] = f_gaussian(pts1[i, ], c, uBase);
end;
sd_MC_equiv = std(fVals) / sqrt(N);
run check_test("RQMC Halton: replicate SD < 25% of crude MC SD", (sdB < 0.25 * sd_MC_equiv), 1, 0);
quit;

proc iml;
load module=_all_;
/*----------------------------------------------------------------------
  6. Corner Peak Accuracy: Independently Shifted Sobol, Kuo, and Genz Rules
     Deterministic estimates remain in the comparison tables above.
  ----------------------------------------------------------------------*/
dims = {2, 3, 5, 10, 20};
methods = {"Sobol" "Kuo" "Genz"};
B = 32;

/* Reproduce the benchmark parameters before drawing any random shifts. */
call randseed(202611, 1);
cornerC = j(nrow(dims), max(dims), 0);
do dIdx = 1 to nrow(dims);
   d = dims[dIdx];
   uBase = randfun(1 || d, "Uniform");
   cBase = randfun(1 || d, "Uniform");
   cornerC[dIdx, 1:d] = cBase * (0.925 / sum(cBase));
end;

call randseed(202613, 1);
summaryCornerRQMC = j(nrow(dims)*ncol(methods), 8, .);
rowIdx = 0;
do dIdx = 1 to nrow(dims);
   d = dims[dIdx];
   c = cornerC[dIdx, 1:d];
   exactVal = exactIntegral("f_cornerPeak", c, .);

   do methodIdx = 1 to ncol(methods);
      M = 4096;
      if methodIdx = 1 then
         pts0 = sobol(d, M - 1);
      else if methodIdx = 2 then
         pts0 = korobovLattice(d, M);
      else do;
         M = 5003;
         pts0 = korobovLattice(d, M);
      end;

      estB = j(B, 1, .);
      do r = 1 to B;
         ptsShift = randShift(pts0);
         estB[r] = qmcQuadRow("f_cornerPeak", ptsShift, c, .);
      end;
      run check_test("RQMC Corner Peak: nonmissing replicate estimates",
                     any(cmiss(estB)), 0, 0);
      meanB = mean(estB);
      seB = std(estB) / sqrt(B);
      relErr = abs(meanB - exactVal) / abs(exactVal);
      rowIdx = rowIdx + 1;
      summaryCornerRQMC[rowIdx, ] = d || methodIdx || M || B || exactVal || meanB || seB || relErr;
   end;
end;

run check_test("RQMC Corner Peak: nonmissing estimates, standard errors, and relative errors",
               any(cmiss(summaryCornerRQMC)), 0, 0);
do methodIdx = 1 to ncol(methods);
   idx = loc(summaryCornerRQMC[, 2] = methodIdx);
   maxRelErr = max(summaryCornerRQMC[idx, 8]);
   testName = cat("RQMC ", methods[methodIdx], ": mean of 32 shifts < 10% relative error on Corner Peak");
   run check_test(testName, (maxRelErr < 0.10), 1, 0);
end;

/* OPTIONAL: MethodID 1=Sobol, 2=Kuo, 3=Genz; SE is across independent shifts. */
/*
cnames = {"d" "MethodID" "M" "B" "Exact" "RQMC_Est" "SE" "RelErr"};
print summaryCornerRQMC[colname=cnames format=BESTD10.];
*/
quit;
