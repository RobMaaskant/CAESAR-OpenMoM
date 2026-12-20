@echo off
cd /d "%~dp0"
if not defined AEDT_EXE if defined ANSYSEM_ROOT251 set "AEDT_EXE=%ANSYSEM_ROOT251%\ansysedt.exe"
if not defined AEDT_EXE (
  echo Set ANSYSEM_ROOT251 or AEDT_EXE to the installed AEDT release.
  exit /b 2
)
for %%F in (Printed.aedt Printed.aedtresults printed_hfss.log hfss.log validation.log convergence.txt LastAdaptive.csv Sweep.csv) do if exist "%%F" (
  echo Use a fresh folder. Existing output %%F found.
  exit /b 3
)
"%AEDT_EXE%" -ng -RunScriptAndExit "%~dp0printed_hfss.py"
