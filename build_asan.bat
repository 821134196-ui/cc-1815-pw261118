@echo off
rem ASan build for the small-scale programs only. The 600k-cell RSS test
rem must run from the normal build\ output, because AddressSanitizer shadow
rem memory inflates the working set and would invalidate the 144 MiB gate.
setlocal
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
if not exist build_asan mkdir build_asan
set COMMON=/nologo /std:c++20 /EHsc /Zi /fsanitize=address /O1 /utf-8 /Isrc /Fobuild_asan\\ /Fdbuild_asan\\
echo [asan] gen_data
cl %COMMON% src\gen_data.cpp /Fe:build_asan\gen_data.exe || exit /b 1
echo [asan] inverse
cl %COMMON% src\inverse_cli.cpp /Fe:build_asan\inverse.exe || exit /b 1
echo [asan] test_convergence
cl %COMMON% src\test_convergence.cpp /Fe:build_asan\test_convergence.exe || exit /b 1
echo [asan] test_verify
cl %COMMON% src\test_verify.cpp /Fe:build_asan\test_verify.exe || exit /b 1
echo [asan] test_memory (build only; RSS gate must use the non-ASan binary)
cl %COMMON% src\test_memory.cpp /Fe:build_asan\test_memory.exe || exit /b 1
echo [asan] build OK. Example: build_asan\test_convergence.exe
endlocal
