@echo off
rem ECHO - menu para lanzar las simulaciones con doble clic (sin escribir comandos)
rem Javier Castillo Villalobos, dic 2026
chcp 65001 >nul
cd /d "%~dp0"
set "BASE=%~dp0"
set PYTHONIOENCODING=utf-8
set PYTHONUTF8=1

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
echo    3  casos_ab.py             sin/con resistencia 3 W       15 s
echo    4  montecarlo.py           Monte Carlo con 25 mm       2 min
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
echo.
echo Lanzando las 15 seguidas (unos 8 minutos). No cierres la ventana:
echo cada una va diciendo OK o ERROR, y todo lo que sale se guarda en resultados_todas.txt
echo.
echo Resultados de todas las simulaciones de ECHO - %date% %time% > "%BASE%resultados_todas.txt"
set /a N=0
for %%S in ("calculos cargas" "termico echo_termico" "termico casos_ab" "termico montecarlo" "termico montecarlo 1000 40" "termico mapa_espesor_anclajes" "termico convergencia" "termico termostato" "termico condensacion" "termico humedad" "estructura placa_base" "estructura modos_caja" "estructura choque" "estructura antena" "estructura venteo") do call :lanza_log %%~S
echo.
echo Terminado. Abro resultados_todas.txt con todo lo que ha salido.
start "" notepad "%BASE%resultados_todas.txt"
pause
goto menu

rem Igual que :lanza pero sin pausa, escribiendo la salida en resultados_todas.txt
:lanza_log
set /a N+=1
<nul set /p "=  [%N%/15] %2.py %3 %4 ... "
>> "%BASE%resultados_todas.txt" echo.
>> "%BASE%resultados_todas.txt" echo ==================== %1\%2.py %3 %4 ====================
pushd "%BASE%%1"
python %2.py %3 %4 >> "%BASE%resultados_todas.txt" 2>&1
if errorlevel 1 (echo ERROR, mira resultados_todas.txt) else (echo OK)
popd
exit /b 0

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
pause
exit /b 0
