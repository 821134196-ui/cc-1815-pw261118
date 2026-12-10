@echo off
rem Run AddressSanitizer checks on the small-scale programs.
rem Prerequisite: run run_all.bat once so data\ exists.
rem The 600k-cell RSS gate is NOT run under ASan (shadow memory inflates RSS).
setlocal
cd /d "%~dp0"
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
call "%~dp0build_asan.bat"
if errorlevel 1 exit /b 1
set ASAN_OPTIONS=detect_leaks=0:abort_on_error=1

echo [asan] test_convergence
build_asan\test_convergence.exe
if errorlevel 1 exit /b 1

if not exist data\obs_dual.csv (
    echo [asan] data missing; run run_all.bat first.
    exit /b 1
)
if not exist results\asan_dual mkdir results\asan_dual
if not exist results\asan_masked mkdir results\asan_masked
echo [asan] inverse dual
build_asan\inverse.exe --obs data\obs_dual.csv --outdir results\asan_dual --segments 15
if errorlevel 1 exit /b 1
echo [asan] inverse masked
build_asan\inverse.exe --obs data\obs_masked_probe2.csv --outdir results\asan_masked --segments 15
if errorlevel 1 exit /b 1
echo [asan] ALL ASan CHECKS PASSED
endlocal
