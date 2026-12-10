@echo off
setlocal DisableDelayedExpansion
cd /d "%~dp0"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0bootstrap\start_windows.ps1" --verify
set "CHECK_EXIT=%ERRORLEVEL%"
if "%CHECK_EXIT%"=="0" echo Project data and restart check passed. See process_cx8\data. Use START_ANALYSIS.cmd for formal models.
if not "%CHECK_EXIT%"=="0" echo Check stopped. Read PROGRESS.html.
pause
exit /b %CHECK_EXIT%
