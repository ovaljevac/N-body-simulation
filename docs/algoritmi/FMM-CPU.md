# Fast Multipole Method na CPU-u

FMM, Direct i Barnes–Hut računaju ubrzanje istog 3D sistema iz istih položaja, masa i Plummerovog parametra `epsilon`. Direct sabira pojedinačna djelovanja, a Barnes–Hut procjenjuje djelovanje udaljene ćelije na pojedino tijelo pomoću mase i centra mase. FMM prenosi razvoj **sa izvorne ćelije na ciljnu ćeliju** u fazi M2L. Sva tijela u ciljnoj ćeliji i njenim potomcima koriste taj doprinos.

## Stablo i interakcije

FMM i Barnes–Hut dijele geometriju korijenske kocke i podjelu u oktante. FMM čuva geometrijski centar ćelije, poluširinu `h` i poluprečnik `r`, izmjeren kao najveća udaljenost tijela od centra ćelije. List može imati više tijela. Podjela staje na zadanom kapacitetu, maksimalnoj dubini, podudarnim položajima ili ako se poluširina više ne može prepoloviti.

Obilazak kreće od uređenog para (korijen, korijen). Par ćelija mora sadržavati disjunktne raspone tijela da bi se mogao prihvatiti kao udaljen. Dodatno se traži `r_izvor + r_cilj < s * |c_cilj - c_izvor|`, gdje je `s = --fmm-separation`. Kada kriterij prođe, par ide na listu za M2L. Ako su oba čvora listovi i kriterij ne prolazi, računaju se pojedinačne interakcije P2P. U preostalim slučajevima dijeli se veća ćelija koja ima djecu. Njeni neprazni potomci na tom nivou dijele njen raspon tijela bez preklapanja.

Počevši od svih uređenih parova tijela u korijenu, svaki korak ili obradi cijeli raspon u jednom paru ćelija ili ga podijeli na manje disjunktne raspone. Zato se svaki doprinos obuhvati tačno jednom. P2P preskače vlastiti indeks. Različita tijela na istom položaju ostaju valjani izvori. Kriterij `s=0` isključuje M2L i računa P2P preko cijelog izvornog raspona za svaki ciljni list, bez materijalizacije svih parova listova.

## Razvoj Plummerovog jezgra

Neka su `c_t` i `c_s` centri ciljne i izvorne ćelije, `R = c_t - c_s`, a `d = sqrt(|R|² + epsilon²)`. Uvedimo normalizovane pomake `u = (x_i - c_t)/h_t` i `v = (c_s - x_j)/h_s`. Tada je `w = (h_t*u + h_s*v)/d`, a pozitivno skalarno jezgro glasi

```text
K(w) = Q(w)^(-1/2)/d
Q(w) = 1 + 2*(R/d)·w + w·w
```

Fizički potencijal je `-G * sum(m_j*K)`. Ubrzanje je njegov negativni gradijent po položaju cilja, odnosno `G * grad(sum(m_j*K))`. Epsilon je zato dio i bliskog P2P proračuna i koeficijenata udaljenog jezgra.

Za višeindeks `a = (ax, ay, az)` oznaka `|a|` je ukupni stepen, a `w^a` je proizvod odgovarajućih stepena komponenti. Koeficijenti `K_a` dolaze iz identiteta `Q(w)*(w·grad K) = -(K/2)*(w·grad Q)`. Budući da `w·grad` množi homogeni član njegovim stepenom, novi koeficijent zavisi samo od onih jedan ili dva stepena niže. Za `n = |a| > 0`, uz `K_0 = 1/d` i `K_b = 0` kad `b` ima negativnu komponentu, račun je

```text
K_a = -[(2n-1) sum_k (R_k/d) K_(a-e_k) + (n-1) sum_k K_(a-2e_k)]/n
```

Za `p = --fmm-order` računaju se članovi potencijala ukupnog stepena do `p+1`. Deriviranjem se dobija razvoj ubrzanja do stepena `p`. Podržani su redovi 1–6. Momenti, koeficijenti i sabiranja u FMM-u koriste `double` u oba builda. Opcija `NBODY_DOUBLE` određuje preciznost ulaznih i izlaznih nizova i integratora.

| Faza | Račun |
| --- | --- |
| P2M | Sabira `M_b = sum_j m_j * v_j^b` za izvore u listu. |
| M2M | Binomnim razvojem prevodi potpisane pomake i veličinu ćelije sa djeteta u koordinatni sistem roditelja. Momenti djece se sabiraju po roditelju. |
| M2L | Za svaki par i lokalni član `a` sabira `binom(a+b,b) * K_(a+b) * (h_t/d)^|a| * (h_s/d)^|b| * M_b` preko `|a+b| ≤ p+1`. Lokalna konstanta se može izostaviti jer joj je gradijent nula. |
| L2L | U lokalni polinom roditelja uvrštava pomak centra djeteta i njegov odnos poluširina, pa rezultat dodaje lokalnom polinomu djeteta. |
| L2P | U listu evaluira gradijent lokalnog polinoma u položaju tijela i dijeli ga poluširinom lista radi prelaska na fizičke koordinate. |
| P2P | Dodaje tačna bliska djelovanja. Konačno ubrzanje se množi sa `G` i upisuje u izvorni poredak tijela. |

## Tri CPU izvedbe

| Backend | Rad |
| --- | --- |
| `fmm_sequential` | Sve faze na jednoj niti. Generiše Taylorove koeficijente jezgra za svaki prihvaćeni par pri M2L. |
| `fmm_optimized` | Ponovo koristi koeficijente za isti vektor pomaka centara. Ograničeni keš ima 64 slota po niti i traje jednu evaluaciju. Epsilon i red fiksni su unutar poziva. Omjeri poluširina se i dalje računaju za konkretan par. |
| `fmm_openmp` | Isti keš po niti. P2M/M2M prolaze nivoe odozdo prema gore, M2L paralelizuje po ciljnoj ćeliji, L2L prolazi nivoe odozgo prema dolje, a L2P/P2P obrađuju ciljne listove. |

Gradnja stabla i lista interakcija je sekvencijalna. Implicitne OpenMP barijere odvajaju nivoe i faze. Svaka radna jedinica upisuje samo koeficijente ili ubrzanja svog cilja i sabira doprinose istim redoslijedom. To izbjegava zajedničke redukcije i omogućava iste rezultate pri različitom broju niti. Keš je naročito koristan kada se ponavljaju pomaci ćelija iste veličine. Njegova korist zavisi od rasporeda, reda razvoja i broja pogodaka.

Pri fiksnom redu i ograničenom prosječnom broju interakcija po ćeliji, formiranje i prenos razvoja te bliska evaluacija mogu skalirati približno linearno. Gradnja stabla obilazi tijela po nivoima. Dublja struktura, više prihvaćenih parova, veći red ili veliki listovi na granici dubine povećavaju trošak. Stablo i liste zauzimaju memoriju proporcionalnu broju čvorova i uskladištenih parova. Broj bliskih parova može rasti ako razdvajanje rijetko prolazi. Jedan FMM poziv ponovo gradi stablo i liste jer simulator može promijeniti položaje u svakom koraku.

## Pokretanje i provjere

Komande iz foldera `implementacija/` nakon Release builda na Windowsu

```powershell
./build/nbody_bench.exe --algorithm fmm --n 2048 --threads 4 --fmm-order 4 --fmm-separation 0.5 --output results/fmm/raw.csv
./build/nbody_bench.exe --backend fmm_openmp --mode simulate --n 257 --steps 20
./build/nbody_bench.exe --backend fmm_sequential --n 257 --fmm-separation 0
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm all --sizes 512 2048 8192 --threads 1 4 --repeats 5 --steps 3 --out results/fmm-scaling
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm fmm --sizes 2048 --threads 1 4 --repeats 5 --steps 3 --fmm-order 2 4 6 --fmm-separation 0.5 --out results/fmm-order
python scripts/plot_cpu_results.py results/fmm-scaling/summary.csv
python scripts/plot_cpu_results.py results/fmm-order/summary.csv
```

Grafikoni prikazuju vrijeme u zavisnosti od broja tijela u seriji skaliranja i u zavisnosti od reda razvoja u FMM seriji sa fiksnim brojem tijela. Sjenčenje obuhvata raspon minimum–maksimum.

Zadani parametri su `p=4`, `s=0.5`, kapacitet lista 8 i maksimalna dubina 32. Na zajedničkom benchmarku `tree_seconds_per_step` uključuje stablo i liste interakcija, a `force_seconds_per_step` uključuje svih šest računskih faza i pripremu njihovih koeficijenata. `fmm_m2l_pairs` i `fmm_p2p_pairs` su brojevi uređenih parova ćelija odnosno izvornih raspona u posljednjoj force evaluaciji. Broj pojedinačnih P2P interakcija zavisi i od broja tijela u svakom obrađenom rasponu.

Testovi koriste Direct FP64 referencu na zamrznutom stanju. Egzaktni režim provjeravaju analitički par, duplikati, dubina i kratka simulacija. Aproksimacija se provjerava na uniformnoj i klasterisanoj raspodjeli sa 513 tijela, nejednakim masama, dva epsilona i različitim redovima razvoja. Red 6 mora smanjiti grešku reda 2 barem dvostruko i dati manje od 1% relativne L2 greške na tim ulazima. Keširana izvedba i OpenMP s jednom i četiri niti provjeravaju se na tačnu jednakost s osnovnom izvedbom.

Izolovani profilerski program može se graditi opcijom `-DNBODY_PROFILE=ON`. Primjer sa četiri niti i redom `p=4`

```powershell
./build/nbody_profile.exe --backend fmm_openmp --n 8192 --threads 4 --seconds 12 --fmm-order 4 --fmm-separation 0.5
```

## Lokalna CPU mjerenja

Windows, AMD Ryzen 5 5600H (6 jezgri, 12 logičkih procesora), GCC 15.2.0, CMake Release, FP32 ulaz i izlaz, bez `NBODY_NATIVE`. Force benchmark koristi seed 42, `G=1`, `epsilon=0.01`, kapacitet lista 8, maksimalnu dubinu 32, jedno zagrijavanje i pet ponavljanja po tri evaluacije. U tabelama je medijana zidnog vremena jedne evaluacije. Relativna L2 greška je izračunata prema zajedničkoj Direct FP64 referenci izvan tajmera. Serija poređenja koristi N = 512, 2.048 i 8.192.

### Vrijeme, tačnost i ubrzanje na 8.192 tijela

| Izvedba | Niti | Uniformno, ms | Uniformno, L2 % | Klasterisano, ms | Klasterisano, L2 % |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct OpenMP + SIMD | 4 | 35,74 | 0,000027 | 42,11 | 0,000034 |
| Barnes–Hut OpenMP + SIMD, theta=0.5 | 4 | 23,68 | 0,18170 | 23,86 | 0,33917 |
| FMM osnovni, p=4, s=0.5 | 1 | 1.015,86 | 0,03504 | 794,49 | 0,03565 |
| FMM keširani, p=4, s=0.5 | 1 | 983,41 | 0,03504 | 804,31 | 0,03565 |
| FMM OpenMP, p=4, s=0.5 | 4 | 337,67 | 0,03504 | 278,01 | 0,03565 |

U odnosu na keširanu serijsku izvedbu, FMM OpenMP je bio 2,91× brži na uniformnom i 2,89× na klasterisanom ulazu. Priprema stabla i lista interakcija u toj izvedbi trajala je oko 40 ms odnosno 35 ms. FMM je obradio 657.199 M2L parova na uniformnom i 533.566 na klasterisanom ulazu. Sam keš je na uniformnom ulazu smanjio vrijeme, dok je na klasterisanom ulazu vrijeme bilo blago veće.

Barnes–Hut je s ovim parametrima imao kraće vrijeme, a FMM manju aproksimacijsku grešku. Ta vremena pripadaju različitim nivoima tačnosti. Za poređenje vremena pri sličnoj grešci treba upariti kriterije iz više BH i FMM serija.

### Uticaj reda razvoja na 2.048 tijela

FMM OpenMP na četiri niti, `s=0.5`.

| Red p | Uniformno, ms | Uniformno, L2 % | Klasterisano, ms | Klasterisano, L2 % |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 21,59 | 0,22020 | 14,07 | 0,26674 |
| 4 | 41,97 | 0,03511 | 29,07 | 0,03826 |
| 6 | 99,73 | 0,00671 | 62,76 | 0,00705 |

Prelazak sa reda 2 na 6 smanjio je grešku približno 33× na uniformnom i 38× na klasterisanom ulazu. Pri istom kriteriju razdvajanja vrijeme evaluacije poraslo je oko 4,6× odnosno 4,5×.

### Uticaj kapaciteta lista na 8.192 tijela

FMM OpenMP na četiri niti, `p=4`, `s=0.5`. Kapacitet 8 je iz prve serije. Za 32 i 64 ponovljeni su isti ulazi i protokol uz `--leaf-capacity`.

| Kapacitet | Uniformno, ms | Uniformno, L2 % | Klasterisano, ms | Klasterisano, L2 % |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 337,67 | 0,03504 | 278,01 | 0,03565 |
| 32 | 70,05 | 0,00930 | 57,44 | 0,01125 |
| 64 | 70,26 | 0,00930 | 68,57 | 0,01111 |

Kapacitet 32 smanjio je vrijeme oko 4,8× na oba ulaza. Broj M2L parova pao je na 77.560 na uniformnom i 40.432 na klasterisanom ulazu. Veći listovi mijenjaju odnos M2L i direktnog rada. Kapacitet 64 imao je slično vrijeme na uniformnom ulazu i više vrijeme na klasterisanom.

```powershell
foreach ($cap in 32,64) {
    foreach ($dist in 'uniform','clustered') {
        ./build/nbody_bench.exe --backend fmm_openmp --n 8192 --threads 4 --distribution $dist --leaf-capacity $cap --repeats 5 --steps 3 --output "results/fmm-leaf/$dist-$cap.csv"
    }
}
```

## Literatura

- Rio Yokota, *12 Steps to a Fast Multipole Method on GPUs*, Taylorovi razvoji, gradnja stabla i faze. [Predavanje 1](04_FMM_Yokota_Lecture_1.pdf), [predavanje 2](05_FMM_Yokota_Lecture_2.pdf), [predavanje 3](06_FMM_Yokota_Lecture_3.pdf).
- Rio Yokota i Lorena A. Barba, tok FMM proračuna i paralelizacija. [A Tuned and Scalable Fast Multipole Method](07_FMM_Tuning_OpenMP_SIMD_Yokota_Barba.pdf).
- Rio Yokota, obilazak dva stabla i izbor parova ćelija. [An FMM Based on Dual Tree Traversal for Many-Core Architectures](https://arxiv.org/abs/1209.3516).
