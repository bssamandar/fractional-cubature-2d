@echo off
REM Windows uchun bitta .exe fayl yasash (Python 3.10+ o'rnatilgan bo'lishi kerak)
python -m pip install -r requirements.txt pyinstaller
python -m PyInstaller --onefile --windowed --name FracCub2D --collect-submodules scipy.special FracCub2D.py
echo Tayyor: dist\FracCub2D.exe
pause
