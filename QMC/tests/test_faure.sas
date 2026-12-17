proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../faure.sas";

actual = faure_KTB(2, 2, 7);
correct = {0 0,
           4 4,
           2 6,
           6 2,
           1 5,
           5 1,
           3 3,
           7 7} / 8;
run check_test("faure_KTB: first eight binary points", actual, correct, 0);

points = faure_KTB(3, 3, 8);
correct = {0 0 0,
           3 3 3,
           6 6 6,
           1 4 7,
           4 7 1,
           7 1 4,
           2 8 5,
           5 2 8,
           8 5 2} / 9;
run check_test("faure_KTB: first nine ternary points", points, correct);

actual = faure_KTB(2, 1, 4);
correct = {0, 4, 2, 6, 1} / 8;
run check_test("faure_KTB: one dimension and a power boundary", actual, correct, 0);

actual = faure_KTB(2, 2, 1);
correct = {0 0, 1 1} / 2;
run check_test("faure_KTB: one-digit expansion", actual, correct, 0);

actual = all(points >= 0 & points < 1);
correct = 1;
run check_test("faure_KTB: unit hypercube", actual, correct, 0);
