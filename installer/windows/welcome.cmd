@echo off
rem Run by the Start-menu entry "kt command line": a command window in the results folder, with kt on its PATH for this
rem window (whether or not kt was added to the user's PATH at install time).
set "PATH=%~dp0;%PATH%"
set "KT_RESULTS=%CD%"
echo.
kt --version
echo Large primes of 20 kinds in four families: K*2^^m -/+ 1 (twins, single
echo primes, pairs, triples, chains, bi-twins), primes on powers of a base b,
echo sums of a few powers of 2 or 3, and spiral primes on the square and
echo triangular grids: sieve, tests, proofs and certificates.
echo.
echo This window is open in the folder:
echo   %CD%
echo Hunts started in this window write their record, sieve file and
echo certificates here (KT_RESULTS is set to this folder for this window).
echo A hunt names its results folder in its first line.
echo.
echo The window (the Start-menu entry "kt" opens it too):
echo   kt gui                     start, watch and stop hunts in a window
echo.
echo First steps on the command line:
echo   kt kinds                   list the kinds of prime that --kind takes
echo   kt devices                 list the graphics cards found
echo   kt selftest --device gpu   check the graphics card, if there is one
echo   kt hunt record --digits 10000 --minutes 5 --tag first
echo   kt hunt record --kind riesel --digits 1000 --primes 2 --tag first_riesel
echo   kt hunt record --kind gm-norm --digits 300 --primes 1 --tag first_gm
echo   kt hunts                   list the hunts in this folder
echo   kt recheck certs\FILE.cert  check a certificate again
echo.
echo Stop a hunt with Ctrl+C. Run the same command again to resume it.
echo kt --help and kt hunt record --help list every option.
echo The user guide: %~dp0USER_GUIDE.md
echo.
