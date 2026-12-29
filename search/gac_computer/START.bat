@echo off
python gac.py go
python check.py world
python see.py world world.png
start world.png
pause
