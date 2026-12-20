@echo off
setlocal
pushd "%~dp0"
call "%~dp0msvc_env.bat" || (popd & endlocal & exit /b 1)
set RC=0
cl /O2 /EHsc /arch:AVX2 /DNDEBUG /std:c++17 /Fe:gbm_approx.exe gbm_approx.cpp >build_approx.log 2>&1
if errorlevel 1 (echo BUILD-FAILED & type build_approx.log & set RC=1) else (echo BUILD-OK)
popd & endlocal & exit /b %RC%
