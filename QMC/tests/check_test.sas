start check_test(test_name, computed, correct, tol=1E-12);
   failed = 0;
   maxDiff = .;
   if nrow(computed) ^= nrow(correct) | ncol(computed) ^= ncol(correct) then
      failed = 1;
   else if all(computed = .) && all(correct = .) then
      failed = 0;
   else if any(cmiss(computed)) | any(cmiss(correct)) then
      failed = 1;
   else do;
      maxDiff = max(abs(computed - correct));
      failed = (maxDiff > tol);
   end;
   if failed then do;
      msg = cat("--- ", test_name, " --- FAILS ---");
      print msg[L=""], maxDiff;
      if nrow(computed) <= 20 && ncol(computed) <= 20 then
         print computed correct;
      else print "Matrices are too large to print.";
   end;
finish;
store module=(check_test);
