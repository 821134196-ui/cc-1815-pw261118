@echo off
rem Reproduce every delivery check end to end:
rem build -> generate data -> MMS convergence -> dual-probe inversion
rem -> masked-probe inversion -> acceptance checks -> 600k-cell RSS.
rem Run from the project root in cmd.exe:  run_all.bat
setlocal
cd /d "%~dp0"
call "%~dp0build.bat"
if errorlevel 1 exit /b 1

if not exist data mkdir data
if not exist results\dual mkdir results\dual
if not exist results\masked mkdir results\masked

echo.
echo ============ [1/5] generate data (fine grid, fixed seed) ============
build\gen_data.exe --outdir data
if errorlevel 1 exit /b 1

echo.
echo ============ [2/5] MMS spatial convergence (order ^>= 2) ============
build\test_convergence.exe
if errorlevel 1 exit /b 1

echo.
echo ============ [3/5] inverse: dual probes (L/4 + 3L/4) ============
build\inverse.exe --obs data\obs_dual.csv --outdir results\dual --segments 15 --sigma 0.05 --zgate 2.0 --grid 101 --order 4
if errorlevel 1 exit /b 1

echo.
echo ============ [4/5] inverse: masked probe (only x=L/4) ============
build\inverse.exe --obs data\obs_masked_probe2.csv --outdir results\masked --segments 15 --sigma 0.05 --zgate 2.0 --grid 101 --order 4
if errorlevel 1 exit /b 1

echo.
echo ============ [5/5] acceptance checks + 600k-cell RSS ============
build\test_verify.exe
if errorlevel 1 exit /b 1
build\test_memory.exe
if errorlevel 1 exit /b 1

echo.
echo ============================================================
echo  ALL CHECKS PASSED
echo  artifacts: data\ (observations + truth\), results\dual\,
echo  results\masked\, build\ (binaries)
echo ============================================================
endlocal
