# Paralelna N-body simulacija

Projekat iz predmeta **Paralelni računarski sistemi** upoređuje brzinu i tačnost tri algoritma za gravitacionu simulaciju: Direct, Barnes–Hut i Fast Multipole Method (FMM). Svi algoritmi koriste isti Newtonov model s Plummerovim omekšavanjem i leapfrog integrator.

Trenutna verzija ima **15 CPU izvedbi**, po pet za svaki algoritam. Podržava FP32 i FP64 ulaz i izlaz, provjeru ubrzanja prema direktnoj FP64 referenci, CSV mjerenja te odvojene 2D i 3D Windows prikaze. Oba prikaza koriste Windows GDI. U 3D prikazu perspektivna projekcija i sortiranje čestica po dubini rade na CPU-u.

| Algoritam | Proračun | CPU izvedbe |
| --- | --- | --- |
| Direct | Sabira gravitaciono djelovanje svakog para tijela. | Sekvencijalna, blokovska, SIMD, OpenMP i OpenMP + SIMD |
| Barnes–Hut | Predstavlja dovoljno udaljenu ćeliju ukupnom masom u centru mase. | Rekurzivna, iterativna, OpenMP, SIMD i OpenMP + SIMD |
| FMM | Prenosi multipolne razvoje između udaljenih ćelija, uz direktnu obradu bliskih parova. | Sekvencijalna, keširana, OpenMP, SIMD i OpenMP + SIMD |

## Windows paket

Preuzmite [Windows x64 ZIP](https://github.com/ovaljevac/N-body-simulation/releases/tag/v0.1.0) i raspakujte ga. Pokrenite `nbody_viewer.exe` za 2D ili `nbody_viewer3d.exe` za 3D simulaciju. Za benchmark iz terminala koristite `nbody_bench.exe`. Kratak primjer komande nalazi se u `UPUTSTVO.txt` unutar paketa.

## Pokretanje iz izvornog koda

Potreban je CMake 3.20 ili noviji i GCC ili Clang s podrškom za C++20 i OpenMP. Na Windowsu se koristi GCC/MinGW-w64. Python i Matplotlib služe za obradu rezultata i grafikone.

Iz korijena repozitorija, u PowerShellu:

```powershell
cd implementacija
./scripts/build_windows.ps1 -Native
./build/nbody_bench.exe --algorithm all --n 1024 --threads 4 --output results/local/raw.csv
./build/nbody_viewer.exe
```

Za 3D prozor, FP64 build, Linux i detaljne opcije benchmarka pogledati [upute za implementaciju](implementacija/README.md). Za popis opcija benchmarka pokrenuti `nbody_bench --help`.

## Struktura repozitorija

| Putanja | Sadržaj |
| --- | --- |
| [implementacija/src/](implementacija/src/) | Model tijela, integrator, solveri i zajedničke operacije nad octree stablom |
| [implementacija/main.cpp](implementacija/main.cpp) i [tests.cpp](implementacija/tests.cpp) | Benchmark i numeričke provjere |
| [implementacija/scripts/](implementacija/scripts/) | Build, grupna mjerenja, grafikoni i profilisanje |
| [implementacija/vizualizacija/](implementacija/vizualizacija/) i [vizualizacija3d/](implementacija/vizualizacija3d/) | Zasebni 2D i 3D prikazi |
| [docs/](docs/README.md) | Izvještaji, dokumentacija algoritama i literatura |

## Mjerenja

- [Finalna CPU analiza](docs/finalna-cpu-analiza/Finalna-CPU-analiza.pdf) prikazuje vremena, grešku, skaliranje sa 1, 2, 4 i 8 niti, keš i udio CPU ciklusa po funkcijama iz VTune-a.
- [Kratka CPU analiza](docs/kratka-cpu-analiza/Kratka-CPU-analiza.pdf) daje pregled ranijih mjerenja i poređenje kompaktnih i prethodnih Barnes–Hut čvorova.
- [FMM na CPU-u](docs/algoritmi/FMM-CPU.md) opisuje Plummerov razvoj, faze algoritma i mjerenja uticaja reda razvoja i kapaciteta lista.

Benchmark se pokreće bez grafičkog prikaza. Mjerenja s različitih računara treba tumačiti prema postavkama navedenim u svakom izvještaju. Buildovi, CSV rezultati i sirovi profili nastaju lokalno.

## Plan GPU faze

CUDA izvedbe su planirani nastavak. Za Direct su predviđeni osnovni kernel i obrada blokova izvora u dijeljenoj memoriji. Početne Barnes–Hut i FMM izvedbe predviđaju pripremu stabla na CPU-u. GPU bi radio Barnes–Hut obilazak te bliske (P2P) i udaljene (M2L) interakcije FMM-a. Pri poređenju s CPU-om planirano je odvojeno mjeriti pripremu, prijenos podataka i izvršavanje kernela, uz provjeru tačnosti na istim ulazima.
