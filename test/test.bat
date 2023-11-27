@echo off
clang++ main.cpp -pedantic-errors -Wall -Wextra -I .\ouchitest\include\ -I ..\include\ -std=c++20 -static -O3 -g -march=native -o testall.exe -fconstexpr-steps=2109999999 -static && echo ----- && .\testall.exe 2> test.txt
