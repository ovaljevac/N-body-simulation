# Dokumentacija N-body projekta

## Izvještaji

- [Finalna CPU analiza](finalna-cpu-analiza/Finalna-CPU-analiza.pdf) obuhvata grešku, VTune profilisanje i poređenje ubrzanja i efikasnosti po broju niti (str. 21).
- [Kratka CPU analiza](kratka-cpu-analiza/Kratka-CPU-analiza.pdf) donosi ranije mjerenje i poređenje veličine Barnes–Hut čvorova.
- [FMM na CPU-u](algoritmi/FMM-CPU.md) opisuje matematički razvoj, implementaciju i eksperimente.

## Naučna i stručna literatura

### Direct N-body

- Lars Nyland, Mark Harris i Jan Prins (2007). *Fast N-Body Simulation with CUDA*. Poglavlje 31 u knjizi *GPU Gems 3*. Direktni gravitacioni račun i CUDA blokiranje. [Poglavlje](algoritmi/01_Direct_NBody_CUDA_GPU_Gems_3.pdf)
- Robert G. Belleman, Jeroen Bédorf i Simon F. Portegies Zwart (2008). *High performance direct gravitational N-body simulations on graphics processing units II: An implementation in CUDA*. Članak u časopisu *New Astronomy*, 13(2), 103–112. [DOI](https://doi.org/10.1016/j.newast.2007.07.004) · [Autorska verzija](https://arxiv.org/abs/0707.0438)

### Barnes–Hut

- Joshua Barnes i Piet Hut (1986). *A hierarchical O(N log N) force-calculation algorithm*. Članak u časopisu *Nature*, 324, 446–449. [DOI](https://doi.org/10.1038/324446a0)
- Martin Burtscher i Keshav Pingali (2011). *An Efficient CUDA Implementation of the Tree-Based Barnes Hut n-Body Algorithm*. Poglavlje 6 u knjizi *GPU Computing Gems Emerald Edition*, str. 75–92. [Poglavlje](algoritmi/03_Barnes_Hut_CUDA_Burtscher_Pingali_2011.pdf)

### Fast Multipole Method

- Leslie Greengard i Vladimir Rokhlin (1987). *A Fast Algorithm for Particle Simulations*. Članak u časopisu *Journal of Computational Physics*, 73(2), 325–348. [DOI](https://doi.org/10.1016/0021-9991%2887%2990140-9)
- Walter Dehnen (2014). *A fast multipole method for stellar dynamics*. Članak u časopisu *Computational Astrophysics and Cosmology*, 1, članak 1. [Izdavač](https://link.springer.com/article/10.1186/s40668-014-0001-7)
- Rio Yokota i Lorena A. Barba (2012). *A Tuned and Scalable Fast Multipole Method as a Preeminent Algorithm for Exascale Systems*. Članak u časopisu *The International Journal of High Performance Computing Applications*. [Izdavač](https://journals.sagepub.com/doi/10.1177/1094342011429952) · [Autorska verzija](algoritmi/07_FMM_Tuning_OpenMP_SIMD_Yokota_Barba.pdf)
- Rio Yokota (2013). *An FMM Based on Dual Tree Traversal for Many-Core Architectures*. Članak u časopisu *Journal of Algorithms & Computational Technology*, 7(3), 301–324. [DOI](https://doi.org/10.1260/1748-3018.7.3.301) · [Autorska verzija](https://arxiv.org/abs/1209.3516)

### Poređenje algoritama

- Guy E. Blelloch i Girija Narlikar (1997). *A Practical Comparison of N-Body Algorithms*. Poglavlje u knjizi *Parallel Algorithms*, DIMACS Series, sv. 30. Poređenje aproksimativnih metoda pri sličnom nivou greške. [Poglavlje](algoritmi/08_Practical_Comparison_NBody_Algorithms.pdf)

## Tehnička dokumentacija za paralelizaciju

| PDF | Izvor i namjena | Stranica |
| --- | --- | ---: |
| [01 OpenMP primjeri](paralelizacija/01_OpenMP_Examples_5.2.2.pdf) | OpenMP ARB: *OpenMP Application Programming Interface Examples*, 5.2.2, april 2024. Paralelne petlje, raspoređivanje, sinhronizacija i SIMD. [Izvor PDF-a](https://www.openmp.org/wp-content/uploads/openmp-examples-5.2.2-final.pdf) | 578 |
| [02 CUDA priručnik](paralelizacija/02_CUDA_Programming_Guide.pdf) | NVIDIA: *CUDA Programming Guide*, izdanje 13.4.2, 10. septembar 2026. GPU model, niti, blokovi, memorija i sinhronizacija. [Izvor PDF-a](https://docs.nvidia.com/cuda/cuda-programming-guide/pdf/cuda-programming-guide.pdf) | 734 |
| [03 OpenCL API specifikacija](paralelizacija/03_OpenCL_API_Specification.pdf) | Khronos: *The OpenCL Specification*, v3.1.2, 17. septembar 2026. Host API, uređaji, konteksti, redovi naredbi, baferi i profilisanje. [Izvor PDF-a](https://registry.khronos.org/OpenCL/specs/unified/pdf/OpenCL_API.pdf) | 672 |
| [04 OpenCL kratki priručnik](paralelizacija/04_OpenCL_Reference_Guide_3.0.pdf) | Khronos: *OpenCL 3.0 Reference Guide*, revizija 09/2022. Kratka referenca API-ja i jezika. [Izvor PDF-a](https://www.khronos.org/files/opencl30-reference-guide.pdf) | 12 |
| [05 OpenCL C specifikacija](paralelizacija/05_OpenCL_C_Specification.pdf) | Khronos: *The OpenCL C Specification*, v3.1.2, 17. septembar 2026. Jezik za GPU kernele, memorijski prostori i ugrađene funkcije. [Izvor PDF-a](https://registry.khronos.org/OpenCL/specs/unified/pdf/OpenCL_C.pdf) | 330 |
