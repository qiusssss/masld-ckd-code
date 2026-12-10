@echo off
setlocal DisableDelayedExpansion
cd /d "%~dp0"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0bootstrap\start_windows.ps1" %*
set "ANALYSIS_EXIT=%ERRORLEVEL%"
echo.
if not "%ANALYSIS_EXIT%"=="0" echo Analysis stopped. Read the error above and process_cx8\run_logs. Completed caches are retained.
pause
exit /b %ANALYSIS_EXIT%
