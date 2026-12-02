proc iml;
%include "check_test.sas";
%include "../discrepancy.sas";
%include "../halton.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../vdc.sas";
%include "../randshift.sas";
%include "../sobmat.sas";
%include "../sobol.sas";

/*----------------------------------------------------------------------
  TEST 0: Exact Analytical Identities for L2StarDiscrepancy
  ----------------------------------------------------------------------*/
/* 1D left-endpoint grid {0, 1/N, ..., (N-1)/N} has exact D*_N = 1 / (sqrt(3)*N) */
N1 = 100;
gridLeft = T(0:(N1 - 1)) / N1;
actual = L2StarDiscrepancy(gridLeft);
correct = 1 / (sqrt(3) * N1);
run check_test("L2Star: exact 1D left-endpoint grid", actual, correct, 1e-14);

/* Single point x1 in [0,1]^d has exact closed-form Warnock value */
x1 = {0.2 0.4 0.6 0.8};
d1 = ncol(x1);
actual = L2StarDiscrepancy(x1);
correct = sqrt( 3##(-d1) - (2##(1 - d1)) * prod(1 - x1##2) + prod(1 - x1) );
run check_test("L2Star: exact single-point 4D formula", actual, correct, 1e-14);

/*----------------------------------------------------------------------
  TESTS 1 & 2: 5D Halton Convergence Rate & Ratio to Expected MC Baseline
  ----------------------------------------------------------------------*/
bases = {2, 3, 5, 7, 11};
d = nrow(bases) * ncol(bases);
N_vals = 100 // T(do(1000, 5000, 1000));
nSteps = nrow(N_vals);

L2_Halton = j(nSteps, 1, .);
E_L2_MC   = j(nSteps, 1, .);

do i = 1 to nSteps;
   N = N_vals[i];
   pts = halton(bases, N);
   L2_Halton[i] = L2StarDiscrepancy(pts);
   E_L2_MC[i]   = sqrt( (2##(-d) - 3##(-d)) / N );
end;

ratio = L2_Halton / E_L2_MC;
N_MC_needs = N_vals # (1 / (ratio ## 2));

/* 1a. Discrepancy decreases monotonically with N */
isMonotone = all(L2_Halton[2:nSteps] < L2_Halton[1:(nSteps - 1)]);
run check_test("L2Star: 5D Halton discrepancy decreases monotonically", isMonotone, 1, 0);

/* 1b. Overall log-log convergence slope is steeper than MC (-0.5) */
overallSlope = (log(L2_Halton[nSteps]) - log(L2_Halton[1])) /
               (log(N_vals[nSteps])    - log(N_vals[1]));
run check_test("L2Star: 5D Halton log-log slope steeper than -0.65", (overallSlope < -0.65), 1, 0);

/* 2a. Discrepancy ratio vs. expected MC is < 1.0 everywhere and < 0.5 for N >= 1000 */
beatsMC = all(ratio < 1.0) & all(ratio[2:nSteps] < 0.5);
run check_test("L2Star: 5D Halton ratio < 1.0 (all N) and < 0.5 (N >= 1000)", beatsMC, 1, 0);

/* 2b. Ratio improves from N=100 to N=5000 and equivalent MC N exceeds 5*N */
improvesOverN = (ratio[nSteps] < ratio[1]) & (N_MC_needs[nSteps] > 5 * N_vals[nSteps]);
run check_test("L2Star: 5D Halton efficiency gain grows with N", improvesOverN, 1, 0);

/*----------------------------------------------------------------------
  TEST 3: 5D Sobol Discrepancy vs. Expected MC Baseline
  ----------------------------------------------------------------------*/
dim = 5;
numPts = 1000;
pts = sobol(dim, numPts - 1);
L2_Sobol = L2StarDiscrepancy(pts);
E_L2_MC = sqrt((2##(-dim) - 3##(-dim)) / numPts);
isBetterThanMC = (L2_Sobol < 0.5 * E_L2_MC);
run check_test("sobol: 5D L2-star discrepancy well below MC", isBetterThanMC, 1, 0);

/*----------------------------------------------------------------------
  TEST 4: Cranley-Patterson Shifted 2D Halton Discrepancy
  ----------------------------------------------------------------------*/
call randseed(12345);
bases = {2 3};
dim = ncol(bases);
numPts = 1000;
pts = halton(bases, numPts);
E_L2_MC = sqrt((2##(-dim) - 3##(-dim)) / numPts);
do trial = 1 to 3;
   shifted = randShift(pts);
   L2_ShiftedHalton = L2StarDiscrepancy(shifted);
   isBetterThanMC = (L2_ShiftedHalton > 0 &
                     L2_ShiftedHalton < 0.25 * E_L2_MC);
   label = cat("randShift: 2D Halton L2-star discrepancy below 25% of MC, trial=",
               strip(char(trial)));
   run check_test(label, isBetterThanMC, 1, 0);
end;
