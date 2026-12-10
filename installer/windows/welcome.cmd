@echo off
rem Run by the Start-menu entry "kt": a command window in the results folder, with kt on its PATH for this
rem window (whether or not kt was added to the user's PATH at install time).
set "PATH=%~dp0;%PATH%"
set "KT_RESULTS=%CD%"
echo.
kt --version
echo Twin primes K*2^^m -/+ 1: sieve, tests, proofs and certificates.
echo.
echo This window is open in the folder:
echo   %CD%
echo Hunts started in this window write their record, sieve file and
echo certificates here (KT_RESULTS is set to this folder for this window).
echo A hunt names its results folder in its first line.
echo.
echo First steps:
echo   kt devices                 list the graphics cards found
echo   kt selftest --device gpu   check the graphics card, if there is one
echo   kt hunt record --digits 10000 --minutes 5 --tag first
echo.
echo Stop a hunt with Ctrl+C. Run the same command again to resume it.
echo kt --help and kt hunt record --help list every option.
echo The user guide: %~dp0USER_GUIDE.md
echo.
