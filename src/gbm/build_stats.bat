@echo off
setlocal
pushd "%~dp0"
call "%~dp0msvc_env.bat" || (popd & endlocal & exit /b 1)
set RC=0
cl /O2 /EHsc /arch:AVX2 /DNDEBUG /std:c++17 /Fe:gbm_stats.exe gbm_stats.cpp >build_stats.log 2>&1
if errorlevel 1 (echo BUILD-FAILED & type build_stats.log & set RC=1) else (echo BUILD-OK)
popd & endlocal & exit /b %RC%
