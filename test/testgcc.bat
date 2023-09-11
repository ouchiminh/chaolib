@echo off
g++ main.cpp -Wall -g -Wextra -I .\ouchitest\include\ -I ..\include\ -std=c++20 -O3 -o testall.exe && .\testall.exe
