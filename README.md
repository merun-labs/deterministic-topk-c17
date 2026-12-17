# `deterministic-topk-c17` — Cross-Libc `qsort` Instability & L1D Min-Heap Top-k (`ZND-13 v1.2`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25341288.svg)](https://doi.org/10.5281/zenodo.25341288)
[![Standard: ISO C17](https://img.shields.io/badge/Standard-ISO%20C17-00599C.svg)]()
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--8291--4263-A6CE39.svg)](https://orcid.org/0009-0009-8291-4263)

Reproducible, zero-dependency ISO C17 artifact accompanying **ZND-13 (`v1.2.0`, ACM/USENIX artifact evaluation guidelines)**:
> *Deterministic Top-k Selection with Total Lexicographic Tie-Breaking in L1D Cache*  
> Author: **R. Morbeck** (Merun Labs, Brasília, DF, Brazil · ORCID [`0009-0009-8291-4263`](https://orcid.org/0009-0009-8291-4263))

## Companion Preprints (CC BY 4.0)
- **English:** [`paper/ZND-13_Deterministic_TopK_L1D_C17_EN.pdf`](paper/ZND-13_Deterministic_TopK_L1D_C17_EN.pdf)
- **Português (PT-BR):** [`paper/ZND-13_TopK_Deterministico_L1D_C17_PT-BR.pdf`](paper/ZND-13_TopK_Deterministico_L1D_C17_PT-BR.pdf)

## Dual-Silicon Key Findings
- **Live Cross-Libc `qsort` Tie Divergence (`N=1,024, k=32`):**
  - Windows 11 / MSVC UCRT naive `qsort`: `0xb41a1ac6721e2ea5` (**DIFF!**)
  - Ubuntu 26.04 / GNU `glibc` naive `qsort`: `0x4eb23fbbc3454806`
  - Total-order `(score DESC, id ASC)` & L1D Min-Heap on **BOTH OSes**: **`0x4eb23fbbc3454806`** (bit-identical)
- **Static ISA Gate (`ZND-06`):** `topk_minheap_det` certified **`0 FP / 0 FMA / 0 DIV / 0 __chkstk / 0 EVEX`** on both MSVC (`168 insns`) and GCC (`255 insns`).
- **ABBA Speedup vs. `qsort` (`N=65,536`, `k=1..256`, stack `<= 2 KiB`):** **`49.6×–206.5×`** on bare-metal Intel Arrow Lake v1.2 ([`results/linux_arrow_lake_v12.txt`](results/linux_arrow_lake_v12.txt), `8/8 PASS`, `rIQR 0.77%–2.85%`; v1.1 `48.5×–205.9×`) and **`64.5×–215.4×`** on AMD Zen 2.

## Build & Reproduce
```bash
make all && make run && make disasm
```
```bat
build_msvc.bat
```

## License & Methodology Note
- Source code: **MIT License** ([`LICENSE`](LICENSE)). Preprints in `paper/`: **CC BY 4.0**.
- *Methodology Note:* Drafting, scripting, and technical verification of this repository were AI-accelerated under human architectural direction and validated directly on bare-metal Windows and Linux hardware.
