proc iml;
%include "check_test.sas";
%include "../convertbase.sas";
%include "../cbe.sas";
%include "../vdc.sas";
%include "../halton.sas";
%include "../randshift.sas";

call randseed(12345);
dim = {1 2 3 10 50};
numPtsVec = {1 2 1000};
do j = 1 to ncol(dim);
   d = dim[j];
   bases = FirstPrimes(d);
   do i = 1 to ncol(numPtsVec);
      numPts = numPtsVec[i];
      original = halton_KTB(bases, numPts);
      do trial = 1 to 3;
         points = randShift(original);
         label = cat("randShift: d=", strip(char(d)),
                     ", n=", strip(char(numPts)),
                     ", trial=", strip(char(trial)));

         actual = nrow(points) || ncol(points);
         correct = numPts || d;
         run check_test(cat(label, ": output dimensions"), actual, correct, 0);

         actual = all(points >= 0 & points < 1);
         run check_test(cat(label, ": unit hypercube"), actual, 1, 0);

         actual = any(points ^= original);
         run check_test(cat(label, ": points are shifted"), actual, 1, 0);

         /* The Halton origin reveals the shift shared by every row. */
         correct = mod(original + points[1, ], 1);
         run check_test(cat(label, ": common shift modulo one"), points, correct);
      end;
   end;
end;
quit;

