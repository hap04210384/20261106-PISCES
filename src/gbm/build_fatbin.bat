@echo off
setlocal
pushd "%~dp0"
call "%~dp0msvc_env.bat" || (popd & endlocal & exit /b 1)
set NVCC=nvcc.exe
where nvcc >nul 2>nul || set NVCC="C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.8\bin\nvcc.exe"
set GEN=-gencode=arch=compute_86,code=sm_86 -gencode=arch=compute_89,code=sm_89 -gencode=arch=compute_90,code=sm_90 -gencode=arch=compute_120,code=sm_120 -gencode=arch=compute_120,code=compute_120
set RC=0
%NVCC% -O3 -DNDEBUG -std=c++17 %GEN% -Xcompiler /EHsc -o gbm_router.exe gbm_router.cu >build_router_fat.log 2>&1
if errorlevel 1 (echo ROUTER-FAILED & type build_router_fat.log & set RC=1) else (echo ROUTER-OK)
%NVCC% -O3 -DNDEBUG -std=c++17 %GEN% -Xcompiler /EHsc -o gbm_pair_gpu.exe gbm_pair_gpu.cu >build_pair_fat.log 2>&1
if errorlevel 1 (echo PAIR-FAILED & type build_pair_fat.log & set RC=1) else (echo PAIR-OK)
%NVCC% -O3 -DNDEBUG -std=c++17 %GEN% -Xcompiler /EHsc -o gpu_probe.exe gpu_probe.cu >build_probe.log 2>&1
if errorlevel 1 (echo PROBE-FAILED & type build_probe.log & set RC=1) else (echo PROBE-OK)
popd & endlocal & exit /b %RC%
