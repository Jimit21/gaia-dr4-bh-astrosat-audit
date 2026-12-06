@echo off
title Project Setup - Python .venv & Git Tracking
echo ======================================================
echo  Setting up Python (.venv) and local Git tracking
echo ======================================================
echo.

python --version
if errorlevel 1 (
    echo [ERROR] Python is not installed or not in PATH!
    echo Download Python 3.10+ from https://www.python.org/downloads/
    echo and check "Add Python to PATH" during install.
    echo.
    pause
    exit /b 1
)

echo.
echo [1/4] Creating local virtual environment (.venv)...
python -m venv .venv
if errorlevel 1 (
    echo [ERROR] Failed to create .venv.
    pause
    exit /b 1
)

echo.
echo [2/4] Upgrading pip...
.\.venv\Scripts\python.exe -m pip install --upgrade pip

echo.
echo [3/4] Installing core science libraries (astropy, astroquery, pandas, numpy, matplotlib, scipy)...
.\.venv\Scripts\python.exe -m pip install astropy astroquery pandas numpy matplotlib scipy
if errorlevel 1 (
    echo [ERROR] Package install failed. Check internet and retry.
    pause
    exit /b 1
)

echo.
echo [4/4] Initializing local Git change-tracking...
git --version >nul 2>&1
if errorlevel 1 (
    echo [INFO] Git not installed. Totally fine - HANDOFF.md & CHANGELOG.md still track everything!
) else (
    if not exist ".git" (
        git init
        echo [OK] Local Git repository initialized!
    ) else (
        echo [OK] Git already initialized.
    )
)

echo.
echo ======================================================
echo  ALL DONE! Open this folder in Codex, Antigravity,
echo  or any AI tool and use PROMPTS_CHEATSHEET.md!
echo ======================================================
echo.
pause
