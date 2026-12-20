@echo off
rem Quick CPU benchmark. Usage: benchmark\run_benchmark.bat [exe-dir]
setlocal
set HERE=%~dp0
where python >nul 2>nul
if errorlevel 1 (echo ERROR: python not found on PATH & exit /b 1)
python "%HERE%run_benchmark.py" %*
endlocal
