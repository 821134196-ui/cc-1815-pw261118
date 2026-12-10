@echo off
rem Build script (Windows / MSVC). Run from cmd.exe in the project root.
setlocal
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 (
    echo [build] vcvars64.bat not found. Install VS2022 BuildTools first.
    exit /b 1
)
if not exist build mkdir build

set COMMON=/nologo /std:c++20 /EHsc /O2 /W4 /wd4100 /utf-8 /Isrc /Fobuild\\

echo [build] gen_data.exe
cl %COMMON% src\gen_data.cpp /Fe:build\gen_data.exe || exit /b 1
echo [build] inverse.exe
cl %COMMON% src\inverse_cli.cpp /Fe:build\inverse.exe || exit /b 1
echo [build] test_convergence.exe
cl %COMMON% src\test_convergence.cpp /Fe:build\test_convergence.exe || exit /b 1
echo [build] test_verify.exe
cl %COMMON% src\test_verify.cpp /Fe:build\test_verify.exe || exit /b 1
echo [build] test_memory.exe
cl %COMMON% src\test_memory.cpp /Fe:build\test_memory.exe || exit /b 1
echo [build] OK. Binaries are in build\
endlocal
