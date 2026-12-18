proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../sobol.sas";

/**********************************/
/* 1. Tests for sobolmat function */
/**********************************/

matrices = sobmat(3, 3);
correct = {1 0 0 1 1 1 1 0 1,
           0 1 0 0 1 0 0 1 1,
           0 0 1 0 0 1 0 0 1};
run check_test("sobmat: three packed direction matrices", matrices, correct, 0);

actual = sobmat(1, 5);
correct = I(5);
run check_test("sobmat: first dimension is identity", actual, correct, 0);

actual = sobmat(3, 1);
correct = {1 1 1};
run check_test("sobmat: single-digit blocks", actual, correct, 0);

matrices = sobmat(3, 9);
actual = matrices[ , 18];
correct = {1, 0, 0, 0, 0, 0, 0, 0, 1};
run check_test("sobmat: second-dimension recurrence", actual, correct, 0);

actual = matrices[ , 27];
correct = {1, 1, 1, 0, 1, 0, 0, 0, 1};
run check_test("sobmat: third-dimension recurrence", actual, correct, 0);

matrices = sobmat(20, 9);
actual = matrices[ , 180];
correct = {1, 1, 1, 0, 0, 0, 0, 1, 1};
run check_test("sobmat: twentieth-dimension recurrence", actual, correct, 0);

actual = all(matrices = 0 | matrices = 1);
correct = 1;
run check_test("sobmat: binary coefficients", actual, correct, 0);

/*******************************/
/* 2. Tests for sobol function */
/*******************************/

points = sobol(8, 3);
correct = {0 0 0,
           4 4 4,
           2 6 2,
           6 2 6,
           1 5 7,
           5 1 3,
           3 3 5,
           7 7 1} / 8;
run check_test("sobol: first eight source-ordered points", points, correct, 0);

actual = nrow(points) || ncol(points);
correct = {8 3};
run check_test("sobol: requested matrix shape", actual, correct, 0);

actual = sobol(2, 1);
correct = {0, 1} / 2;
run check_test("sobol: one dimension and one digit", actual, correct, 0);

actual = sobol(1, 3);
correct = {0 0 0};
run check_test("sobol: single point", actual, correct, 0);

shortPoints = sobol(6, 3);
correct = points[1:6, ];
run check_test("sobol: non-power-of-two prefix", shortPoints, correct, 0);

longPoints = sobol(16, 3);
actual = longPoints[1:8, ];
run check_test("sobol: prefix across digit lengths", actual, points, 0);

do dimIndex = 1 to 3;
   actual = floor(16 * longPoints[ , dimIndex]);
   call sort(actual, 1);
   correct = T(0:15);
   run check_test("sobol: one-dimensional binary balance", actual, correct, 0);
end;

longPoints = sobol(257, 3);
actual = longPoints[257, ];
correct = {1 257 465} / 512;
run check_test("sobol: direction recurrence beyond eight digits", actual, correct, 0);

/* Test 8: 2D (0, 4, 2)-net balance on a 4 x 4 dyadic grid for N = 16 points */
pts16 = sobol(16, 3);
cellX = floor(4 * pts16[ , 1]); /* 0..3 */
cellY = floor(4 * pts16[ , 2]); /* 0..3 */
actual = 4 * cellX + cellY;     /* Unique cell index in 0..15 */
call sort(actual, 1);
correct = T(0:15);
run check_test("sobol: 2D (0,4,2)-net 4x4 grid balance", actual, correct, 0);

invalidArgs = {0 -1 1.5 . .A};
do i = 1 to ncol(invalidArgs);
   actual = sobol(invalidArgs[i], 3);
   run check_test(cat("sobol: invalid point count case ", char(i)), actual, .);
   actual = sobol(1, invalidArgs[i]);
   run check_test(cat("sobol: invalid dimension case ", char(i)), actual, .);
end;

actual = sobol({8 16}, 3);
run check_test("sobol: nonscalar point count", actual, .);
actual = sobol(1, {2 3});
run check_test("sobol: nonscalar dimension", actual, .);
actual = sobol(1, 21);
run check_test("sobol: rejects dimension above direction table limit", actual, .);

actual = sobol(2, 20);
correct = j(1, 20, 0) // j(1, 20, 0.5);
run check_test("sobol: largest supported dimension", actual, correct, 0);
quit;