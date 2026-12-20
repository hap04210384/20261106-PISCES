@echo off
rem Initialize the newest installed MSVC x64 toolset without assuming an edition.
where cl >nul 2>nul && exit /b 0
set "VSWHERE=C:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%VSWHERE%" (
    echo ERROR: Visual Studio C++ toolset not found. Install the Desktop development with C++ workload.
    exit /b 1
)
set "VSDIR="
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR (
    echo ERROR: no MSVC x64 toolset found. Install the Desktop development with C++ workload.
    exit /b 1
)
set "VCVARS=%VSDIR%\VC\Auxiliary\Build\vcvars64.bat"
if not exist "%VCVARS%" (
    echo ERROR: MSVC environment script not found under "%VSDIR%".
    exit /b 1
)
call "%VCVARS%" >nul
where cl >nul 2>nul || (echo ERROR: cl.exe is unavailable after MSVC initialization. & exit /b 1)
exit /b 0
