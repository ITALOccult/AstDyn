# Measurements of the Scientific Reference Manual

Every number of the chapters "Validation", "Case Study" and "Performance
Benchmarks" comes from the programs in this folder, run on 2026-12-17 on
commit a602831 (AstDyn 4.2.1 + fit profiles), Linux x86_64, Intel Xeon
2.10 GHz (4 vCPU), GCC 13.3, de440s.bsp + sb441-n16.bsp.

| Program | Output | Chapter |
|---|---|---|
| `bench_manual.cpp` | `results/bench_manual_a602831_linux.txt` | Performance |
| `bench_io.cpp` | `results/bench_io_a602831_linux.txt` | Performance |
| `case_pompeja/` | `case_pompeja/results/` | Case Study |
| `../../../validation/` | `results/validation_a602831_linux.txt` | Validation |

Build (Linux; on macOS use the Homebrew paths of Eigen, Boost and libomp):

```bash
./build_bench.sh bench_manual.cpp /path/to/build
./bench_manual de440s.bsp sb441-n16.bsp ../../../tools/203_astdys_latest.eq1
./bench_io ../../../tools/203.rwo de440s.bsp
```
