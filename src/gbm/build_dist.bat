@echo off
rem Static-runtime CPU pack build (dist\cpu-windows-x64).
setlocal
pushd "%~dp0"
call "%~dp0msvc_env.bat" || (popd & endlocal & exit /b 1)
if not exist ..\..\dist\cpu-windows-x64 mkdir ..\..\dist\cpu-windows-x64
set RC=0
cl /O2 /EHsc /MT /arch:AVX2 /DNDEBUG /std:c++17 /Fe:..\..\dist\cpu-windows-x64\gbm_count.exe gbm_count.cpp >build_dist.log 2>&1
if errorlevel 1 (echo COUNT-FAILED & set RC=1) else (echo COUNT-OK)
cl /O2 /EHsc /MT /arch:AVX2 /DNDEBUG /std:c++17 /Fe:..\..\dist\cpu-windows-x64\gbm_stats.exe gbm_stats.cpp >>build_dist.log 2>&1
if errorlevel 1 (echo STATS-FAILED & set RC=1) else (echo STATS-OK)
cl /O2 /EHsc /MT /arch:AVX2 /DNDEBUG /std:c++17 /Fe:..\..\dist\cpu-windows-x64\gbm_sim.exe gbm_sim.cpp >>build_dist.log 2>&1
if errorlevel 1 (echo SIM-FAILED & set RC=1) else (echo SIM-OK)
cl /O2 /EHsc /MT /arch:AVX2 /DNDEBUG /std:c++17 /Fe:..\..\dist\cpu-windows-x64\gbm_approx.exe gbm_approx.cpp >>build_dist.log 2>&1
if errorlevel 1 (echo APPROX-FAILED & set RC=1) else (echo APPROX-OK)
if "%RC%"=="0" (echo BUILD-DONE) else (echo BUILD-FAILED & type build_dist.log)
popd & endlocal & exit /b %RC%
