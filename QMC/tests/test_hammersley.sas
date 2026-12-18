proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../vdc.sas";
%include "../halton.sas";
%include "../hammersley.sas";

points = hammersley(4, 3);
correct = {0 0 0} //
          {0.25 0 0} //
          {0.5 0.5 0.333333333333} //
          {0.75 0.25 0.666666666667 };
run check_test("hammersley: source point ordering", points, correct);


actual = hammersley(4, 1);
correct = {0, 1, 2, 3} / 4;
run check_test("hammersley: one dimension", actual, correct, 0);

actual = hammersley(1, 3);
correct = j(1, 3, 0);
run check_test("hammersley: single point", actual, correct, 0);

actual = nrow(points) || ncol(points);
correct = {4 3};
run check_test("hammersley: requested matrix shape", actual, correct, 0);

actual = all(points >= 0 & points < 1);
correct = 1;
run check_test("hammersley: unit hypercube", actual, correct, 0);

numPoints = 1000;
dim = 10;
bases = FirstPrimes(dim - 1);
h = hammersley(numPoints, dim);
actual = h[,1];
correct = T(0:(numPoints - 1)) / numPoints;
run check_test("hammersley: First column", actual, correct);

actual = h[1,];
correct = j(1, dim, 0);
run check_test("hammersley: initial zero row", actual, correct);

actual = h[3,];
correct = (2/numPoints) || (1/ rowvec(bases));
run check_test("hammersley: First non-zero point", actual, correct, 0);

actual = h[100,];
correct = 99/1000 || 35/128 || 226/243 || 98/125 || 2/343 || 118/121 || 98/169 || 226/289 || 62/361 || 142/529 ;
run check_test("hammersley: 100th point", actual, correct);
invalidArgs = {0 -1 1.5 . .A};
do i = 1 to ncol(invalidArgs);
   actual = hammersley(invalidArgs[i], 3);
   run check_test(cat("hammersley: invalid point count case ", char(i)), actual, .);
   actual = hammersley(1, invalidArgs[i]);
   run check_test(cat("hammersley: invalid dimension case ", char(i)), actual, .);
end;

actual = hammersley({2 3}, 3);
run check_test("hammersley: nonscalar point count", actual, .);
actual = hammersley(1, {2 3});
run check_test("hammersley: nonscalar dimension", actual, .);

actual = hammersley(2, 1002);
run check_test("hammersley: unavailable Halton bases", actual, .);
actual = hammersley(3, 1001);
correct = (2/3) || T(1 / FirstPrimes(1000));
run check_test("hammersley: largest supported Halton dimension", actual[3,], correct, 0);

actual = hammersley(1, 1002);
correct = j(1, 1002, 0);
run check_test("hammersley: single point needs no Halton bases", actual, correct, 0);
quit;