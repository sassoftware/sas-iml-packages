proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../vdc.sas";
%include "../halton.sas";

points = halton(5, 3);
correct = ({0, 4, 2, 6, 1} / 8) ||
          ({0, 3, 6, 1, 4} / 9) ||
          ({0, 1, 2, 3, 4} / 5);
run check_test("halton: first five three-dimensional points", points, correct);
actual = halton_KTB({2 3 5}, 5);
run check_test("halton_KTB: explicit prime bases", actual, correct);

actual = nrow(points) || ncol(points);
correct = {5 3};
run check_test("halton: output dimensions", actual, correct, 0);


actual = halton(1, 3);
correct = j(1, 3, 0);
run check_test("halton: single point", actual, correct, 0);
actual = halton_KTB({2 3 5}, 1);
run check_test("halton_KTB: single point", actual, correct, 0);

actual = halton(5, 1);
correct = {0, 4, 2, 6, 1} / 8;
run check_test("halton: one dimension", actual, correct, 0);
actual = halton_KTB(2, 5);
run check_test("halton_KTB: one dimension", actual, correct, 0);

actual = all(points >= 0 & points < 1);
correct = 1;
run check_test("halton: unit hypercube", actual, correct, 0);

bases = FirstPrimes(10);
h = halton(1000, 10);
actual = h[2,];
correct = 1 / bases`;
run check_test("halton: First non-zero point", actual, correct, 0);

actual = h[100,];
correct = 99/128 || 19/243 || 123/125 || 51/343 || 9/121 || 111/169 || 243/289 || 81/361 || 165/529 || 351/841;
run check_test("halton: 100th point", actual, correct, 1E-14);

actual = halton_KTB({3, 2}, 3);
correct = {0 0, 0.3333333333333333 0.5, 0.6666666666666667 0.25};
run check_test("halton_KTB: caller-specified base order and column vector", actual, correct);

actual = halton_KTB({4 9}, 3);
correct = {0 0, 0.25 0.1111111111111111, 0.5 0.2222222222222222};
run check_test("halton_KTB: coprime composite bases", actual, correct);

invalid = {0 -1 1.5 .};
do i = 1 to ncol(invalid);
   actual = halton(invalid[i], 3);
   run check_test(cat("halton: invalid point count case ", char(i)), actual, .);
   actual = halton(1, invalid[i]);
   run check_test(cat("halton: invalid dimension case ", char(i)), actual, .);
end;

actual = halton({2 3}, 3);
run check_test("halton: nonscalar point count", actual, .);
actual = halton(1, {2 3});
run check_test("halton: nonscalar dimension", actual, .);
actual = halton(1, 1001);
run check_test("halton: unavailable prime bases", actual, .);

points = halton(2, 1000);
actual = nrow(points) || ncol(points);
correct = {2 1000};
run check_test("halton: largest supported dimension", actual, correct, 0);
correct = T(1 / FirstPrimes(1000));
run check_test("halton: first thousand prime bases", points[2,], correct, 0);

/*
title "Halton Sequence: bases = (2,3)";
call scatter(h[,1], h[,2]) grid={x y};

title "Halton Sequence: bases = (23,29)";
call scatter(h[,9], h[,10]) grid={x y};
*/
