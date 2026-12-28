@echo off
setlocal
set "PY=python"
if defined AGRO_LAB_PYTHON set "PY=%AGRO_LAB_PYTHON%"
pushd "%~dp0"
"%PY%" -B -X utf8 "scripts\lab\setup_runtime.py" --launch %*
set "RESULT=%ERRORLEVEL%"
if not "%RESULT%"=="0" (
  echo Check Python, GUI support and the dependency report. See references\setup-runtime.md
  pause
)
popd
exit /b %RESULT%
