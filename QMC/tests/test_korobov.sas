proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../vdc.sas";
%include "../korobov.sas";

/* PART 1: HELPER TESTS */

/* Exact lookup hits from the Genz/L'Ecuyer prime table */
run check_test("korobovPrimeGenerator: table hit N=157, d=2",       korobovPrimeGenerator(2, 157),     46, 0);
run check_test("korobovPrimeGenerator: table hit N=1249, d=5",      korobovPrimeGenerator(5, 1249),   165, 0);
run check_test("korobovPrimeGenerator: table corner N=20011, d=31", korobovPrimeGenerator(31, 20011),  8, 0);

/* Return missing when N is not in prime table or d > 31 */
run check_test("korobovPrimeGenerator: non-table N=7, d=3", cmiss(korobovPrimeGenerator(3, 7)), 1, 0);
run check_test("korobovPrimeGenerator: d=32 > 31",        cmiss(korobovPrimeGenerator(32, 157)), 1, 0);


/* PART 2: KOROBOV QMC SEQUENCE TESTS (STRATEGIC d AND N) */

/*--- 1. korobovLat(dim, numPts, multiplier, putZeroRowLast) ---*/
/* Exact rational points for d=3, N=5, a=3 (zero row first) */
pts0 = korobovLat(3, 5, 3);
correct = { 0 0 0,
            1 3 4,
            2 1 3,
            3 4 2,
            4 2 1 } / 5;
run check_test("korobovLat: exact lattice d=3, N=5, a=3 (zero first)", pts0, correct, 1E-15);

/* putZeroRowLast=1 shifts zero row to bottom while preserving remaining rows */
pts1 = korobovLat(3, 5, 3, 1);
correct_last = pts0[2:5, ] // {0 0 0};
run check_test("korobovLat: putZeroRowLast=1 (Handbook order)", pts1, correct_last, 1E-15);

/* Non-coprime multiplier guard */
run check_test("korobovLat: invalid non-coprime multiplier", cmiss(korobovLat(3, 8, 4)), 1, 0);


/*--- 2. extkorobov(dim, numPts) ---*/
/* Exact rational check at d=3, N=4 using Kuo's z = (1, 182667, 279195) */
actual  = extkorobov(3, 4);
correct = { 0.00  0.00  0.00,
            0.50  0.50  0.50,
            0.25  0.75  0.75,
            0.75  0.25  0.25 };
run check_test("extkorobov: exact points d=3, N=4", actual, correct, 1E-15);

/* Exact rational check for non-power-of-2 N=5 (appends vdc(2,5)[5]=1/8 row) */
actual  = extkorobov(3, 5);
correct = correct // { 0.125  0.375  0.375 };
run check_test("extkorobov: exact points non-power-of-2 d=3, N=5", actual, correct, 1E-15);

/* Nested sample-doubling extensibility (d=25: N=64 -> 128 -> 256) */
pts64  = extkorobov(25, 64);
pts128 = extkorobov(25, 128);
pts256 = extkorobov(25, 256);
run check_test("extkorobov: N=64 prefix preserved in N=128 (d=25)",  pts128[1:64, ],  pts64,  0);
run check_test("extkorobov: N=128 prefix preserved in N=256 (d=25)", pts256[1:128, ], pts128, 0);

/* Non-power-of-2 prefix equivalence (N=50 -> 64 -> 100 in d=40) */
pts50  = extkorobov(40, 50);
pts64  = extkorobov(40, 64);
pts100 = extkorobov(40, 100);
run check_test("extkorobov: N=50 slice matches N=64 prefix (d=40)",  pts64[1:50, ],  pts50,  0);
run check_test("extkorobov: N=64 prefix preserved in N=100 (d=40)", pts100[1:64, ], pts64,  0);


/*--- 3. korobov(numPts, dim) Dispatcher Routing ---*/
/* d=1 uses exact 1/N uniform grid via korobovLat(1, N, 1) for any N >= 2 */
run check_test("korobov: d=1 non-prime N=6 uses uniform 1/N grid",
               korobov(6, 1), korobovLat(1, 6, 1, 0), 0);

/* Table prime N=1249 and d=15 <= 31 routes to prime table + korobovLat */
run check_test("korobov: Genz prime table routing (d=15, N=1249)",
               korobov(1249, 15), korobovLat(15, 1249, 24, 0), 0);

/* Composite N=100 (non-power-of-2, non-prime) routes to extkorobov */
run check_test("korobov: composite N=100 routes to extkorobov (d=10)",
               korobov(100, 10), extkorobov(10, 100), 0);

/* Non-Genz prime N=257 routes to extkorobov */
run check_test("korobov: non-Genz prime N=257 routes to extkorobov (d=12)",
               korobov(257, 12), extkorobov(12, 257), 0);

/* Genz prime N=157 with d=32 > 31 now falls through cleanly to extkorobov */
run check_test("korobov: d=32 > 31 with N=157 falls through to extkorobov",
               korobov(157, 32), extkorobov(32, 157), 0);

/* High-dimensional non-power-of-2 N=300 in d=75 routes to extkorobov */
run check_test("korobov: high-dim d=75, N=300 routes to extkorobov",
               korobov(300, 75), extkorobov(75, 300), 0);

/* Out-of-bounds guards (d > 100 or N < 2) still return missing */
run check_test("korobov: rejects d=101 > 100", cmiss(korobov(50, 101)), 1, 0);
run check_test("korobov: rejects N=1 < 2",     cmiss(korobov(1, 5)),    1, 0);

invalidArgs = {0 -1 1.5 . .A};
do i = 1 to ncol(invalidArgs);
   actual = korobov(invalidArgs[i], 3);
   run check_test(cat("korobov: invalid point count case ", char(i)), actual, .);
   actual = korobov(8, invalidArgs[i]);
   run check_test(cat("korobov: invalid dimension case ", char(i)), actual, .);
end;

actual = korobov({8 16}, 3);
run check_test("korobov: nonscalar point count", actual, .);
actual = korobov(8, {2 3});
run check_test("korobov: nonscalar dimension", actual, .);


/*--- 4. End-to-End QMC Integration for a Non-Power-of-2, Non-Genz Sample Size ---*/
/* d=20, N=5000 (composite): integral of exp(mean(x)) over [0,1]^20 */
X20 = korobov(5000, 20);
f_exp = exp(X20[, :]);
exact_exp = (20 * (exp(1/20) - 1)) ## 20;   /* ~ 1.651599 */
run check_test("QMC integral (d=20, N=5000 composite): exp of coordinate mean",
               mean(f_exp), exact_exp, 5E-4);


/* 1D Latin-hypercube stratification across all d=100 coordinates at N=512 */
pts100 = extkorobov(100, 512);
stratGrid = T(0:511) / 512;
maxStratErr = 0;
do j = 1 to 100;
   col = pts100[, j];
   call sort(col, 1);
   maxStratErr = max(maxStratErr, max(abs(col - stratGrid)));
end;
run check_test("extkorobov: exact 1D stratification across d=100, N=512", maxStratErr, 0, 1E-15);

/* Dimension bound guard (d > 100) */
run check_test("extkorobov: rejects d=101", cmiss(extkorobov(101, 64)), 1, 0);

/* Power-of-2 N = 2^21 exceeds CBC max sample size (1048576) */
run check_test("korobov: rejects N=2^21 > 1048576 (d=5)",
               cmiss(korobov(2097152, 5)), 1, 0);

/*--- 5. High-Dimensional QMC Integration Accuracy Benchmarks ---*/
/* Benchmark 1 (d=20, N=2503 prime table): exp of coordinate mean */
X20 = korobov(2503, 20);
f_exp = exp(X20[, :]);
exact_exp = (20 * (exp(1/20) - 1)) ## 20;   /* ~ 1.651599 */
run check_test("QMC integral (d=20, N=2503 prime): exp of coordinate mean", mean(f_exp), exact_exp, 1E-3);

/* Benchmark 2 (d=20): verify QMC error decays across prime-table sizes for Genz oscillatory cosine */
exact_osc = ((sin(0.25) / 0.25) ## 20) * cos(5);
X_small = korobov(2503, 20);
err_small = abs(mean(cos(0.5 * abs(2 * X_small - 1)[, +])) - exact_osc);
X_large = korobov(20011, 20);
err_large = abs(mean(cos(0.5 * abs(2 * X_large - 1)[, +])) - exact_osc);
run check_test("QMC convergence (d=20): N=20011 beats N=2503 by >5x",
               (err_large < err_small / 5), 1, 0);
*print err_small err_large;

/* Benchmark 3 (d=50, N=8192 CBC lattice): Roos-Arnold quadratic product, exact = 1 */
X50 = korobov(8192, 50);
w50 = 1 / ((1:50) ## 2);
f_quad = (1 + 3 * ((X50 ## 2) - 1/3) # w50)[, #];
run check_test("QMC integral (d=50, N=8192 CBC): quadratic product = 1", mean(f_quad), 1, 5E-4);

/* Benchmark 4 (d=100, N=16384 max dimension): Sobol g-function, exact = 1 */
X100 = korobov(16384, 100);
a100 = (1:100) ## 2;
f_sobol = ((abs(4 * X100 - 2) + a100) / (1 + a100))[, #];
run check_test("QMC integral (d=100, N=16384 CBC): Sobol g-function = 1", mean(f_sobol), 1, 2E-4);

/* Benchmark 5: Return to the Genz oscillatory cosine. Run 10 QMC shifted lattice
   and estiamte integral by using the QMC */
/* Randomized QMC (Cranley-Patterson shifts) for 20D Genz oscillatory integral */
call randseed(2026);
d = 20; N = 2503; B = 10;
X20 = korobov(N, d);
exact_osc = ((sin(0.25) / 0.25) ## d) * cos(0.5 * d / 2);   /* 0.2302153 */

est = j(B, 1, .);
do r = 1 to B;
   u = randfun({1 20}, 'uniform');
   X_shift = korobovShift(X20, u);
   est[r] = mean(cos(0.5 * X_shift[, +]));
end;

qmc_est = mean(est);
se      = std(est) / sqrt(B);
err     = abs(qmc_est - exact_osc);
z_score = (qmc_est - exact_osc) / se;

/* Self-verifying statistical consistency check (estimate within 3 SE of exact) */
run check_test("RQMC (d=20, N=2503, B=10): within 3 SE of exact_osc",
               (err <= 3 * se), 1, 0);

quit;
