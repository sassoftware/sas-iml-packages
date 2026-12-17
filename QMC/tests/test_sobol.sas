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
/* 2. Tests for sobol_KTB function */
/*******************************/

points = sobol_KTB(3, 7);
correct = {0 0 0,
           4 4 4,
           2 6 2,
           6 2 6,
           1 5 7,
           5 1 3,
           3 3 5,
           7 7 1} / 8;
run check_test("sobol_KTB: first eight source-ordered points", points, correct, 0);

actual = nrow(points) || ncol(points);
correct = {8 3};
run check_test("sobol_KTB: source returns N plus one points", actual, correct, 0);

actual = sobol_KTB(1, 1);
correct = {0, 1} / 2;
run check_test("sobol_KTB: one dimension and one digit", actual, correct, 0);

shortPoints = sobol_KTB(3, 5);
correct = points[1:6, ];
run check_test("sobol_KTB: non-power-of-two prefix", shortPoints, correct, 0);

longPoints = sobol_KTB(3, 15);
actual = longPoints[1:8, ];
run check_test("sobol_KTB: prefix across digit lengths", actual, points, 0);

do dimIndex = 1 to 3;
   actual = floor(16 * longPoints[ , dimIndex]);
   call sort(actual, 1);
   correct = T(0:15);
   run check_test("sobol_KTB: one-dimensional binary balance", actual, correct, 0);
end;

longPoints = sobol_KTB(3, 256);
actual = longPoints[257, ];
correct = {1 257 465} / 512;
run check_test("sobol_KTB: direction recurrence beyond eight digits", actual, correct, 0);

/* Test 8: 2D (0, 4, 2)-net balance on a 4 x 4 dyadic grid for N = 16 points */
pts16 = sobol_KTB(3, 15);
cellX = floor(4 * pts16[ , 1]); /* 0..3 */
cellY = floor(4 * pts16[ , 2]); /* 0..3 */
actual = 4 * cellX + cellY;     /* Unique cell index in 0..15 */
call sort(actual, 1);
correct = T(0:15);
run check_test("sobol_KTB: 2D (0,4,2)-net 4x4 grid balance", actual, correct, 0);

quit;