proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../faure.sas";

actual = faure(8, 2);
correct = {0 0,
           4 4,
           2 6,
           6 2,
           1 5,
           5 1,
           3 3,
           7 7} / 8;
run check_test("faure: first eight binary points", actual, correct, 0);

points = faure(9, 3);
correct = {0 0 0,
           3 3 3,
           6 6 6,
           1 4 7,
           4 7 1,
           7 1 4,
           2 8 5,
           5 2 8,
           8 5 2} / 9;
run check_test("faure: first nine ternary points", points, correct);

actual = faure(5, 1);
correct = {0, 4, 2, 6, 1} / 8;
run check_test("faure: one dimension and a power boundary", actual, correct, 0);

actual = faure(2, 2);
correct = {0 0, 1 1} / 2;
run check_test("faure: one-digit expansion", actual, correct, 0);

actual = all(points >= 0 & points < 1);
correct = 1;
run check_test("faure: unit hypercube", actual, correct, 0);

actual = faure(6, 4);
correct = {0 0 0 0,
           5 5 5 5,
           10 10 10 10,
           15 15 15 15,
           20 20 20 20,
           1 6 11 16} / 25;
run check_test("faure: prime base above composite dimension", actual, correct);
actual = nrow(actual) || ncol(actual);
correct = {6 4};
run check_test("faure: requested matrix shape", actual, correct, 0);

actual = faure(1, 3);
correct = {0 0 0};
run check_test("faure: single point", actual, correct, 0);

actual = faure(1, 0);
run check_test("faure: single point rejects invalid dimension", actual, .);

actual = faure(0, 3);
run check_test("faure: rejects zero point count", actual, .);

actual = faure(2, 1001);
run check_test("faure: unavailable default base returns missing", actual, .);

actual = faure(1, 1001);
run check_test("faure: single point validates default base", actual, .);
