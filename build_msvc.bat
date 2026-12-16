@echo off
setlocal
cl /nologo /O2 /std:c17 /W4 /WX topk_bench.c /Fe:topk_bench.exe || exit /b 1
topk_bench.exe || exit /b 1
