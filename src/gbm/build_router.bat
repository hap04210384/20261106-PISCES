@echo off
setlocal
pushd "%~dp0"
call "%~dp0msvc_env.bat" || (popd & endlocal & exit /b 1)
set NVCC=nvcc.exe
where nvcc >nul 2>nul || set NVCC="C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.8\bin\nvcc.exe"
set RC=0
%NVCC% -O3 -DNDEBUG -std=c++17 -arch=sm_86 -Xcompiler /EHsc -o gbm_router.exe gbm_router.cu >build_router.log 2>&1
if errorlevel 1 (echo BUILD-FAILED & type build_router.log & set RC=1) else (echo BUILD-OK)
popd & endlocal & exit /b %RC%
