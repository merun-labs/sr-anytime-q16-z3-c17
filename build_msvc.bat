@echo off
setlocal
cl /nologo /c /O2 /std:c17 /W4 /WX sr_q16_tu.c /Fosr_q16_tu.obj
if errorlevel 1 exit /b 1
dumpbin /nologo /disasm sr_q16_tu.obj > sr_q16_tu_msvc.asm
if errorlevel 1 exit /b 1
cl /nologo /O2 /std:c17 /W4 /WX sr_bench.c sr_q16_tu.obj /Fe:sr_bench.exe
if errorlevel 1 exit /b 1
sr_bench.exe
if errorlevel 1 exit /b 1
echo BUILD_AND_RUN_OK
