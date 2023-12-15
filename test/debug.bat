@echo off
clang++ main.cpp -pedantic-errors -Wall -Wextra -g -I .\ouchitest\include\ -I ..\include\ -std=c++20 -static -O0 -march=native -o testall.exe -fconstexpr-steps=2109999999 -static
