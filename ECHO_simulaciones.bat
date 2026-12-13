@echo off
rem ECHO - menu para lanzar las simulaciones con doble clic (sin escribir comandos)
rem Javier Castillo Villalobos, dic 2026
chcp 65001 >nul
cd /d "%~dp0"
set "BASE=%~dp0"
set PYTHONIOENCODING=utf-8

rem Busco Anaconda en los sitios normales (igual que en los .bat de Microbotics)
set "CONDA_ROOT="
if exist "%USERPROFILE%\anaconda3\Scripts\activate.bat" set "CONDA_ROOT=%USERPROFILE%\anaconda3"
if not defined CONDA_ROOT if exist "%USERPROFILE%\miniconda3\Scripts\activate.bat" set "CONDA_ROOT=%USERPROFILE%\miniconda3"
if not defined CONDA_ROOT if exist "C:\ProgramData\anaconda3\Scripts\activate.bat" set "CONDA_ROOT=C:\ProgramData\anaconda3"
if not defined CONDA_ROOT if exist "C:\ProgramData\miniconda3\Scripts\activate.bat" set "CONDA_ROOT=C:\ProgramData\miniconda3"
if not defined CONDA_ROOT (echo ERROR: no encuentro Anaconda. Instalalo desde anaconda.com & pause & exit /b 1)
call "%CONDA_ROOT%\Scripts\activate.bat" "%CONDA_ROOT%"

rem Compruebo que estan numpy, scipy y matplotlib; si falta alguna la instalo
python -c "import numpy, scipy, matplotlib" >nul 2>&1
if errorlevel 1 (
    echo Faltan librerias, las instalo una vez...
    python -m pip install numpy scipy matplotlib
)

:menu
set "TODAS="
cls
echo ==============================================
echo   ECHO - calculos y simulaciones de la caja
echo ==============================================
echo.
echo   CALCULOS
echo    1  cargas.py               cuentas a mano              1 s
echo.
echo   TERMICO
echo    2  echo_termico.py         modelo de nodos             10 s
echo    3  casos_ab.py             caso A contra caso B        15 s
echo    4  montecarlo.py           Monte Carlo con 30 mm       2 min
echo    5  montecarlo.py 1000 40   Monte Carlo con 40 mm       2 min
echo    6  mapa_espesor_anclajes   espesor x anclajes          10 s
echo    7  convergencia.py         comprobaciones numericas    5 s
echo    8  termostato.py           calefactor de la SDR        5 s
echo    9  condensacion.py         condensacion y espera       1 s
echo   10  humedad.py              agua dentro de la caja      1 s
echo.
echo   ESTRUCTURA
echo   11  placa_base.py           flexion de la placa base    1 s
echo   12  modos_caja.py           modos sobre los tacos       1 s
echo   13  choque.py               golpes de 10 g y 5 g        10 s
echo   14  antena.py               antena sin tirantes         1 s
echo   15  venteo.py               presion en subida/bajada    2 min
echo.
echo    T  todas seguidas (unos 8 min, guarda todo en resultados_todas.txt)
echo    G  abrir la carpeta con las graficas
echo    S  salir
echo.
set "op="
set /p op=Elige una opcion y pulsa Enter: 

if "%op%"=="1"  call :lanza calculos cargas
if "%op%"=="2"  call :lanza termico echo_termico
if "%op%"=="3"  call :lanza termico casos_ab
if "%op%"=="4"  call :lanza termico montecarlo
if "%op%"=="5"  call :lanza termico montecarlo 1000 40
if "%op%"=="6"  call :lanza termico mapa_espesor_anclajes
if "%op%"=="7"  call :lanza termico convergencia
if "%op%"=="8"  call :lanza termico termostato
if "%op%"=="9"  call :lanza termico condensacion
if "%op%"=="10" call :lanza termico humedad
if "%op%"=="11" call :lanza estructura placa_base
if "%op%"=="12" call :lanza estructura modos_caja
if "%op%"=="13" call :lanza estructura choque
if "%op%"=="14" call :lanza estructura antena
if "%op%"=="15" call :lanza estructura venteo
if /i "%op%"=="T" goto todas
if /i "%op%"=="G" start "" "%BASE%termico\out"
if /i "%op%"=="S" exit /b 0
goto menu

:todas
set "TODAS=1"
echo Lanzando todas. Tarda unos 8 minutos, no cierres la ventana.
(
call :lanza calculos cargas
call :lanza termico echo_termico
call :lanza termico casos_ab
call :lanza termico montecarlo
call :lanza termico montecarlo 1000 40
call :lanza termico mapa_espesor_anclajes
call :lanza termico convergencia
call :lanza termico termostato
call :lanza termico condensacion
call :lanza termico humedad
call :lanza estructura placa_base
call :lanza estructura modos_caja
call :lanza estructura choque
call :lanza estructura antena
call :lanza estructura venteo
) > "%BASE%resultados_todas.txt" 2>&1
echo.
echo Terminado. Abro resultados_todas.txt con todo lo que ha salido.
start "" notepad "%BASE%resultados_todas.txt"
pause
goto menu

rem Ejecuta un script desde su carpeta (los de termico importan echo_termico.py)
rem %1 = carpeta, %2 = script sin .py, %3 %4 = argumentos opcionales
:lanza
echo.
echo ==================== %1\%2.py %3 %4 ====================
pushd "%BASE%%1"
python %2.py %3 %4
if errorlevel 1 echo *** %2.py ha dado un error, mira el mensaje de arriba ***
popd
echo Resultados guardados en %1\out
if not defined TODAS pause
exit /b 0
