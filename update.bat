@echo off
chcp 65001
cd /d %~dp0

echo === Harmonikabau Repository Update ===

:: .gitignore prüfen
if not exist .gitignore (
    echo *.aux > .gitignore
    echo *.log >> .gitignore
    echo *.out >> .gitignore
    echo *.synctex.gz >> .gitignore
    echo .gitignore erstellt
)

:: Zuerst neuesten Stand von GitHub holen (andere Chats pushen hier auch)
git pull --rebase --autostash origin main
if errorlevel 1 (
    echo FEHLER beim Holen des neuesten Stands - nichts hochgeladen, bitte melden.
    pause
    exit /b 1
)

:: Status anzeigen
git status

:: Änderungen hinzufügen
git add .

:: Prüfen ob Änderungen vorhanden
:: Zeitstempel VOR dem if-Block setzen (innerhalb eines Blocks wird %TIMESTAMP%
:: schon beim Einlesen ersetzt und nimmt den alten Wert); PowerShell statt wmic
for /f "tokens=*" %%a in ('powershell -NoProfile -Command "Get-Date -Format 'yyyy-MM-dd HH:mm'"') do set TIMESTAMP=%%a

git diff --cached --quiet
if %errorlevel%==1 (
    git commit -m "Update vom %TIMESTAMP%"
) else (
    echo Keine neuen Änderungen zum Commit
)

:: Hochladen (auch fruehere, noch nicht hochgeladene Commits); Fehler wird angezeigt
git push origin main
if %errorlevel%==0 (echo Stand ist auf GitHub.) else (echo FEHLER beim Hochladen - bitte melden.)

pause