@echo off
REM ===========================================================================
REM  Numerical Methods Solver Lab - Windows build script
REM
REM  Builds every app into the build\ folder with the hardened release flags.
REM  Needs a MinGW gcc on PATH (developed with the GCC 4.6 bundled in
REM  "C:\Program Files (x86)\GFortran\4.6\bin"). Usage:
REM
REM      build.bat            build everything
REM      build.bat ode_gui    build just the ODE / state-space simulator
REM ===========================================================================
setlocal

REM Use -fstack-protector-strong instead if your GCC is 4.9 or newer.
set CFLAGS=-std=c99 -O2 -fstack-protector
set LIBS=-lgdi32 -luser32 -lm
set LDFLAGS=-mwindows -Wl,--nxcompat,--dynamicbase

if not exist build mkdir build

if not "%~1"=="" (
    call :one %~1
    goto :eof
)

for %%A in (ode_gui eq_gui interp_gui diffint_gui pde_gui) do call :one %%A
for %%A in (ode_solver ode_euler) do call :one %%A
goto :eof

:one
if exist "src\%~1.c" (
    set SRC=src\%~1.c
) else (
    set SRC=src\legacy\%~1.c
)
echo Building %~1 ...
gcc %CFLAGS% %SRC% -o build\%~1.exe %LIBS% %LDFLAGS%
goto :eof
