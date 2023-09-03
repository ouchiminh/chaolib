@echo off
clang++ main.cpp -pedantic -Wall -Wextra -I .\ouchitest\include\ -I ..\include\ -std=c++20 -static -march=native -Ofast -o testall.exe -fconstexpr-steps=2109999999 -static && echo ----- && .\testall.exe 2> test.txt
