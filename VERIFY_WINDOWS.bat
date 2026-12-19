@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>&1
if not errorlevel 1 (
    py -3.12 scripts\verify_release.py
) else (
    python scripts\verify_release.py
)
set "status=%errorlevel%"
echo.
if "%status%"=="0" (
    echo Certificate verification completed successfully.
) else (
    echo Verification failed. Install Python 3.12 or check the messages above.
)
pause
exit /b %status%
