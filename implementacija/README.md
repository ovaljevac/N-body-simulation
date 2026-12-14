# N-body CPU implementacija

Direct računa djelovanje pojedinačnih tijela, Barnes–Hut koristi ukupnu masu i centar mase udaljenih grupa, a FMM prenosi razvoj omekšanog potencijala između ćelija. Sva tri algoritma koriste isti fizički model i zajedničku provjeru tačnosti.

Kod, CMake konfiguracija, testovi, benchmark i skripte objedinjeni su u ovom folderu. Sve relativne putanje i komande ispod polaze iz foldera `implementacija/`. Izvještaji i literatura nalaze se u [docs/](../docs/README.md). Generisani rezultati, grafikoni i lokalni metapodaci ostaju u ignorisanom folderu `results/`.

## CPU izvedbe

| Varijanta | Šta se mijenja | Broj niti |
| --- | --- | --- |
| `sequential` | Direktna i-j petlja, SoA podaci, skalarni akumulatori | 1 |
| `blocked` | Blokovi ciljnih i izvornih tijela radi ponovne upotrebe podataka | 1 |
| `simd` | Unutrašnje petlje sa `omp simd` redukcijama | 1 |
| `openmp` | Iste petlje kao `sequential`, uz OpenMP raspodjelu ciljnih tijela | Zadani P |
| `openmp_simd` | Iste SIMD petlje uz OpenMP raspodjelu ciljnih tijela | Zadani P |

Ovih pet Direct varijanti podržavaju `float` i `double`, isti 3D model i iste ulaze. Njihova složenost ostaje O(N²), uz O(N) memoriju.

| Barnes-Hut varijanta | Obilazak i redoslijed ciljeva | Niti |
| --- | --- | --- |
| `bh_sequential` | Rekurzivni obilazak djece, ciljevi izvornim redoslijedom | 1 |
| `bh_optimized` | Iterativni obilazak bez steka, ciljevi prostornim redoslijedom | 1 |
| `bh_openmp` | Isti iterativni obilazak, ciljevi podijeljeni OpenMP nitima | Zadani P |
| `bh_simd` | Iterativni obilazak; SIMD direktnih interakcija u listovima nad prostorno uređenim SoA izvorima | 1 |
| `bh_openmp_simd` | Isti SIMD listovi uz OpenMP raspodjelu ciljnih tijela | Zadani P |

| FMM varijanta | Računanje razvoja | Niti |
| --- | --- | --- |
| `fmm_sequential` | Svih šest faza sa računom koeficijenata pri svakom M2L prenosu | 1 |
| `fmm_optimized` | Keširanje M2L koeficijenata za jednake pomake centara | 1 |
| `fmm_openmp` | Isti keš po niti i podjela računskih faza po ćelijama i nivoima | Zadani P |
| `fmm_simd` | Isti keš i SIMD direktnih interakcija u listovima | 1 |
| `fmm_openmp_simd` | SIMD obrade listova uz OpenMP podjelu računskih faza | Zadani P |

Sva tri algoritma podržavaju FP32/FP64 izlaz i isti integrator. FMM momente, koeficijente i sabiranja računa u `double`. Moduli `vizualizacija/` i `vizualizacija3d/` daju interaktivni 2D i 3D prikaz u Windowsu.

`src/direct.cpp` sadrži tri direktno čitljive funkcije: `sequential`, `blocked` i `openmp`. `src/simd.cpp` sadrži `simd` i `openmp_simd`. Slične petlje su namjerno napisane zasebno da se razlike mogu pokazati i objasniti.

`src/nbody.h` sadrži strukture i deklaracije, a `src/nbody.cpp` inicijalizaciju, provjeru ulaza, izbor funkcije, referentni proračun i integrator. `main.cpp` pokreće benchmark, `tests.cpp` sadrži numeričke testove, a `profile.cpp` priprema radno opterećenje za profiler. Skripte za build, mjerenje i obradu rezultata nalaze se u `scripts/`.

`src/barnes_hut.cpp` sadrži gradnju octree stabla i pet CPU izvedbi. Interni čvorovi i funkcije ostaju u tom jednom izvornom fajlu. Svi testovi su objedinjeni u `tests.cpp`, bez posebnog Barnes-Hut testnog programa.

`src/fmm.cpp` sadrži FMM solver. `src/octree.h` sadrži geometriju korijenske kocke i particionisanje tijela koje dijele Barnes–Hut i FMM.

BH SIMD vektorizuje sabiranje direktnih interakcija unutar listova. Listovi s manje od četiri izvora ostaju skalarni da izbjegnu trošak SIMD redukcije. Gradnja, kriterij otvaranja i obilazak čvorova ostaju skalarni, uz isti theta i fizički model. Dodatni prostorno uređeni nizovi x/y/z/mass pripremaju se pri svakoj gradnji samo za SIMD izvedbe; taj O(N) posao i alokacije ulaze u `tree_seconds` i ukupno vrijeme. Zato se mjeri cijeli solver, uključujući cijenu pripreme. Serijska `bh_simd` je osnova za izdvajanje ubrzanja nitima u `bh_openmp_simd`.

`vizualizacija/main.cpp` sadrži samo prozor, kontrole i crtanje. Njegov `CMakeLists.txt` pravi zasebni `nbody_viewer.exe`, povezan sa postojećim `nbody_core`. Benchmark i testovi ne zavise od prozora.

## Fizički model i podaci

Koristi se Newtonova gravitacija sa Plummerovim omekšavanjem:

```text
dx = x[j] - x[i]; analogno dy i dz
inverse_distance = 1 / sqrt(dx² + dy² + dz² + epsilon²)
a[i] += G * mass[j] * inverse_distance³ * (dx, dy, dz), j != i
```

Podrazumijevano su `G=1`, `epsilon=0.01`, `dt=0.001`. Potencijal za provjeru energije je `-G*m[i]*m[j]/sqrt(r²+epsilon²)`, uz brojanje svakog para jednom. Kinetička energija je `sum(m*v²/2)`.

`Bodies` koristi sedam odvojenih nizova: x/y/z, vx/vy/vz i mass. `Acceleration` sadrži tri izlazna niza. Mase moraju biti pozitivne, G nenegativan, epsilon pozitivan i njegov kvadrat predstavljiv u izabranoj preciznosti. Provjeravaju se dužine nizova i konačnost ulaza. Parametre treba birati tako da međurezultati ne prekorače numerički opseg.

Početni uniformni raspored je u kocki [-1,1]³. Klasterisani raspored su dvije manje kocke sa centrima na x=-0.65 i x=+0.65, poluveličine 0.15. Ukupna početna masa približno je 1; brzine su početno nula. To su kontrolisani testni skupovi za performanse, ne model galaksije u ravnoteži. Generator koristi mt19937_64 i eksplicitno pretvaranje bitova u koordinatu; isti seed i konfiguracija daju isti ulaz. FP64 provjera FP32 testa koristi baš zaokružene FP32 koordinate i mase, pretvorene u double.

## Kako rade optimizacije

Sekvencijalna funkcija prolazi kroz sva izvorna tijela za svaki cilj i preskače vlastito djelovanje. Odvojena funkcija `reference_forces()` računa isti izraz u FP64 iz stvarnih ulaznih koordinata, masa i parametara. Provjera reference je izvan mjerenog vremena.

Blokovski kernel obrađuje ciljni blok, a zatim izvorne blokove. Unutar izvornog bloka više ciljeva koristi iste izvorne podatke. Podrazumijevane veličine su 32 ciljna i 256 izvornih tijela; mijenjaju se parametrima `--target-block` i `--source-block`. Krajnji nepotpuni blok se obrađuje pomoću stvarnog kraja niza. Blokiranje nije garancija ubrzanja: Direct SoA već ima jednostavan pristup memoriji, a dodatne petlje mogu poskupjeti male slučajeve. Vrijednosti blokova nisu predstavljene kao univerzalno optimalne.

SIMD verzija koristi `omp simd reduction(+:sx,sy,sz)`. Da izbjegne grananje za vlastito djelovanje, izvorni interval dijeli na dio prije i poslije ciljnog indeksa. To omogućava stvarno vektorizovanje računanja udaljenosti i sila. Redoslijed sabiranja se razlikuje od sekvencijalnog i poređenje zato koristi tolerancije.

OpenMP raspoređuje ciljna tijela sa `schedule(static)`. Svaka nit upisuje samo ubrzanje svog tijela; nema atomskih operacija niti paralelnog mijenjanja položaja. Svi izvori tokom računanja sila ostaju nepromijenjeni. `target_block` i `source_block` koriste se samo u funkciji `blocked`; ostale verzije ne zavise od veličine bloka.

Za kontrolisan SIMD eksperiment automatska vektorizacija u skalarnom i blokovskom prevodilačkom modulu eksplicitno je isključena. SIMD modul se prevodi zasebno. Koriste se Release optimizacije i `-fno-math-errno`, bez globalnog `-ffast-math`. `NBODY_NATIVE=ON` dodaje `-march=native`; takav binarni program može zahtijevati instrukcije trenutnog procesora. Standardni build bez te opcije je prenosiviji.

U lokalnom GCC build-u SIMD potvrđuju i izvještaj kompajlera i instrukcije `vsqrtps`, `vsqrtpd`, `vdivps`, `vdivpd` u objektnoj datoteci. Sama direktiva u kodu nije uzeta kao dokaz vektorizacije.

## Barnes–Hut: stablo i CPU izvedbe

Gradnja počinje kockom koja obuhvata sva tijela. Svaki unutrašnji čvor dijeli se na najviše osam oktanata. Čvor čuva ukupnu masu, centar mase i raspon tijela koja mu pripadaju. Podjela prestaje na `leaf_capacity` tijela, na `max_depth` ili kada su sve pozicije u čvoru jednake. Višestruki list tada obrađuje svoja tijela direktno. Podrazumijevano su kapacitet lista 8 i maksimalna dubina 32; dozvoljene dubine su 1..64, a korijen ima dubinu 0.

Za udaljeni unutrašnji čvor koristi se kriterij `sirina / udaljenost_do_centra_mase < theta`. U kodu je poređenje kvadrirano da ne zahtijeva dodatni korijen. Parametar `theta` je u rasponu 0..1, podrazumijevano 0.5. Manja vrijednost obično znači više rada i manju grešku, ali greška ne mora biti strogo monotona na svakom skupu. `theta=0` otvara sve čvorove i daje Direct proračun do razlike u redoslijedu sabiranja. Listovi se uvijek računaju direktno.

Čvor koji sadrži ciljno tijelo nikad se ne prihvata kao jedna masa. Pripadnost se provjerava preko raspona indeksa u prostornom poretku, a ne preko poređenja koordinata na granicama. U listu se vlastiti indeks preskače. I udaljene mase i pojedinačna tijela koriste isti Plummerov epsilon kao Direct. Mase i centri mase sabiraju se u `double`, a u čvorovima čuvaju kao `Real`; doprinosi ubrzanja računaju se u izabranoj FP32/FP64 preciznosti.

Sve Barnes–Hut izvedbe grade isto stablo u jednom nizu. Osnovna verzija rekurzivno prati djecu. Optimizovana koristi preorder raspored. Poslije otvaranja ide na sljedeći čvor, a poslije prihvatanja ili lista koristi indeks `next`, iza cijelog podstabla. Ciljeve obrađuje prostornim redoslijedom radi ponovne upotrebe čvorova u kešu, pa rezultat vraća na izvorni indeks tijela. Theta, centar mase i posjećeni izvori jednaki su kao u osnovnoj verziji.

`bh_openmp` raspoređuje te iste ciljeve sa `schedule(static)`. Niti samo čitaju završeno stablo i upisuju različite elemente ubrzanja. Gradnja je sekvencijalna u svih pet verzija, uključena u ukupno vrijeme, i ponavlja se pri svakom novom računanju sila. Ovo nije paralelna gradnja stabla. Očekivano ponašanje na uobičajenim rasporedima je približno O(N log N), ali theta=0 i degenerisani rasporedi mogu vratiti kvadratni posao.

Primjeri iz foldera `implementacija/`:

```powershell
# Sve Barnes–Hut izvedbe na istom ulazu i pri istoj aproksimaciji:
./build/nbody_bench.exe --algorithm barnes_hut --n 4096 --theta 0.5 --threads 4
# Samo jedna verzija; theta=0 isključuje grupisanu aproksimaciju:
./build/nbody_bench.exe --backend bh_optimized --n 257 --theta 0
# Simulacija kretanja i ponovno građenje stabla:
./build/nbody_bench.exe --backend bh_openmp --mode simulate --n 257 --steps 20
# Više theta vrijednosti i broj niti; rezultati ostaju lokalno:
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm barnes_hut --theta 0.2 0.5 0.8 --sizes 257 1024 4096 --threads 1 2 4 --max-relative-error 0.12 --out results/barnes_hut
python scripts/plot_cpu_results.py results/barnes_hut/summary.csv
```

Bez opcije `--algorithm` benchmark bira Direct. `--algorithm all` uključuje Direct, Barnes–Hut i FMM. Eksplicitni `--backend` bira tačno jednu izvedbu.

CSV dodaje algorithm, theta, kapacitet lista, maksimalnu dubinu, toleranciju, broj čvorova, dostignutu dubinu te odvojena vremena gradnje i obilaska po koraku. Oslobađanje stabla i vanjska validacija nisu dio te dvije faze, ali jesu dio ukupnog vremena. Broj čvorova i dubina odnose se na posljednju evaluaciju. Direct u BH faznim kolonama ima nule. Poređenje sa Direct referencom je izvan tajmera i ostaje O(N²), pa veliki ulazi imaju trošak provjere i kada je sam Barnes-Hut brži.

Približni BH prolaz odbija početni rezultat ako relativna L2 greška pređe `--max-relative-error` (podrazumijevano 0.05). To je izmjereni prag za ulaz, ne matematička garancija za svaki theta i svako tijelo. Za theta=0 i za Direct ostaju stroži pragovi 1e-4 u FP32 i 1e-11 u FP64.

## FMM: prenos između ćelija

Udaljene ćelije koriste Kartezijev Taylorov razvoj Plummerovog jezgra. Bliski parovi idu na direktni proračun. `--fmm-order` bira red ubrzanja od 1 do 6 (zadano 4), dok `--fmm-separation` bira kriterij iz intervala [0,1) (zadano 0.5). Vrijednost 0 računa sve parove direktno uz isti octree. Oba hijerarhijska solvera koriste `--leaf-capacity` i `--max-depth`.

```powershell
./build/nbody_bench.exe --algorithm fmm --n 2048 --threads 4 --fmm-order 4 --fmm-separation 0.5
./build/nbody_bench.exe --backend fmm_openmp --mode simulate --n 257 --steps 20
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm fmm --sizes 2048 --threads 1 4 --fmm-order 2 4 6 --out results/fmm-order
python scripts/plot_cpu_results.py results/fmm-order/summary.csv
```

FMM u CSV zapisuje red, kriterij razdvajanja i broj bliskih i udaljenih parova ćelija. Priprema stabla, lista i SIMD izvora je u `tree_seconds_per_step`. Računske faze su u `force_seconds_per_step`, a `fmm_m2l_seconds_per_step` posebno mjeri M2L. Za aproksimaciju se primjenjuje `--max-relative-error`. Serija grupiše mjerenja po redu i kriteriju. Za `fmm_openmp` serijska osnova je `fmm_optimized`, a za `fmm_openmp_simd` je `fmm_simd`. Izvod, faze i rezultate pogledajte u [FMM CPU dokumentaciji](../docs/algoritmi/FMM-CPU.md).

## Leapfrog integracija

Prije prvog koraka izračunati početna ubrzanja. `step()` zatim radi:

1. Pola promjene brzine pomoću postojećeg ubrzanja.
2. Pomjeranje svih položaja za puni dt.
3. Izračun svih novih ubrzanja iz istog novog stanja položaja.
4. Preostalih pola promjene brzine.

Ubrzanja moraju odgovarati trenutnim položajima prije poziva koraka. Solver ne računa i ne pomjera pojedinačno tijelo unutar iste force petlje, što bi miješalo stara i nova stanja. Za veće vremenske korake ili kolaps klastera treba analizirati grešku energije i smanjiti dt; softening sam ne garantuje stabilnu integraciju.

## Build i pokretanje

Potreban je C++20 GCC ili Clang, CMake i OpenMP runtime. Windows je provjeren sa prenosivim GCC/OpenMP alatom. MSVC podrška nije deklarisana jer klasični `/openmp` nije dovoljan za ovaj `omp simd` eksperiment. Linux build koristi komande ispod. Kombinacija Linux/Clang nije lokalno provjerena.

Iz foldera `implementacija/` na Windowsu:

```powershell
./scripts/build_windows.ps1 -Native
./build/nbody_bench.exe --n 4096 --threads 4 --backend all --output results/local/raw.csv
./scripts/build_windows.ps1 -Native -DoublePrecision
./build-double/nbody_bench.exe --n 128 --mode simulate --steps 100 --output results/local/simulation.csv
```

Preciznost se bira pri build-u: `Real` je podrazumijevano `float`, a opcija `NBODY_DOUBLE=ON` bira `double`. Tako nema template-a kroz algoritme ni odabira preciznosti tokom izvršavanja. Stara CLI opcija `--precision` je uklonjena. Za FP64 na Linuxu koristiti `cmake -S . -B build-double -DCMAKE_BUILD_TYPE=Release -DNBODY_DOUBLE=ON`, zatim build i CTest nad tim folderom.

Windows skripta koristi alate sa PATH-a ili prenosive alate iz radnog prostora, ako su prisutni. Na drugom računaru može se zadati `-ToolsBin C:/putanja/w64devkit/bin`, uz CMake na PATH-u. Alati nisu dio izvornog repozitorija i skripta ništa ne preuzima niti sistemski instalira.

Na Linuxu, iz foldera `implementacija/`:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
./build/nbody_bench --algorithm all --n 1024 --threads 4
```

## Interaktivni 2D prikaz

Na Windowsu build skripta pravi i zaseban `build/nbody_viewer.exe`. Prije ponovnog kompajliranja zatvoriti otvoreni prozor simulatora. Pokretanje iz foldera `implementacija/`:

```powershell
./scripts/build_windows.ps1 -Native
./build/nbody_viewer.exe
```

Prozor omogućava izbor broja tijela (1..10000), seeda, početnog rasporeda, svih 15 CPU izvedbi i broja niti. Kriterij theta dostupan je za Barnes–Hut, a red razvoja za FMM. Prikaz koristi FMM kriterij razdvajanja 0.5 i kapacitet lista 8. Dugme Novi bira nasumičan seed. Isti seed i postavke uvijek vraćaju isti početni raspored.

Pri otvaranju prozor očita broj fizičkih jezgri preko Windows API-ja i broj logičkih procesora dostupnih OpenMP-u. Unos niti ograničen je na taj dostupni broj. Status prikazuje veličinu stvarno pokrenutog OpenMP tima, provjerenu pri resetu, odnosno jednu nit za sekvencijalne izvedbe. Niti se ne vežu za konkretne jezgre; njihov raspored određuje operativni sistem. Ovo nije mjera procenta opterećenja CPU-a. Ako očitavanje fizičkih jezgri ne uspije, prikazuje se znak `?`.

Pokreni nastavlja pauzirano stanje. Ako su postavke promijenjene, prvo priprema novo početno stanje. Pauziraj zaustavlja korake, Resetuj vraća početno stanje sa trenutnim postavkama, a Uklopi prikaz centrira kameru. Zum točkom miša mijenja samo pogled. Postavke se tokom rada zaključavaju; za promjenu prvo pauzirati.

Početni položaji dolaze iz istog generatora kao u benchmarku, uz z=0 i početne brzine nula. Ovo je ravanska Newtonova simulacija: isti 3D gravitacioni zakon djeluje u ravni XY, bez uvođenja logaritamskog 2D potencijala. Prozor poziva postojeće `accelerations()` i `step()`; ne kopira algoritme. Četiri fiksna koraka dt=0.002 izvode se pri osvježavanju. Sporiji računar usporava prikaz umjesto da povećava dt. Za jedno tijelo, uz nultu početnu brzinu i bez drugih tijela, položaj ostaje isti.

Prikaz koristi ugrađeni Windows GDI, bez dodatnih grafičkih biblioteka i bez Python zavisnosti. Sve se nalazi u modulu `vizualizacija/`. CMake opcija `-DNBODY_VIEWER=OFF` isključuje taj modul i ostavlja numerički dio, testove i benchmark. FP64 build zasebno pravi `build-double/nbody_viewer.exe`.

Prozor prikazuje posljednji prosjek računanja koraka bez crtanja. Benchmark koristi 3D ulaze, zagrijavanje i ponavljanja, a numerički testovi se pokreću odvojeno.

## Interaktivni 3D prikaz

Modul `vizualizacija3d/` pravi novi `nbody_viewer3d.exe`; postojeći 2D modul i njegov izvršni program ostaju odvojeni. Na Windowsu sa GCC/MinGW-w64, CMake i OpenMP alatima, iz foldera `implementacija/`:

```powershell
cmake -S . -B build-3d -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release -DNBODY_NATIVE=ON -DNBODY_VIEWER_3D=ON -DNBODY_VIEWER=OFF
cmake --build build-3d --parallel 4
ctest --test-dir build-3d --output-on-failure
./build-3d/nbody_viewer3d.exe
```

Prikaz koristi sve tri koordinate položaja i brzine. Svih 15 CPU izvedbi poziva isti `accelerations()` i leapfrog `step()` kao benchmark. Početne brzine su nula. Program izvodi dva koraka `dt=0.001` po osvježavanju, pa sporiji proračun usporava animaciju. Status prikazuje stvarni broj OpenMP niti. Polje Theta aktivno je za Barnes–Hut, a polje Red FMM za svih pet FMM izvedbi. Red razvoja može biti od 1 do 6, s početnom vrijednošću 4. FMM koristi kriterij razdvajanja 0.5.

Lijevo povlačenje mišem rotira kameru, točak zumira, a Uklopi centrira i udaljava pogled da obuhvati trenutno stanje. Perspektiva vraća početni ugao; XY i XZ biraju pogled duž koordinatnih osa. Automatska rotacija radi tokom simulacije i isključuje se ručnim povlačenjem. Kamera ne mijenja fiziku. Početni žičani okvir i podna mreža služe samo kao prostorni orijentir, nisu zidovi simulacije. Čestice se projektuju perspektivno, sortiraju od udaljenih prema bliskim i prikazuju s dubinskim sjenčenjem i veličinom.

Polje **Kapacitet lista** dostupno je za Barnes–Hut i FMM. Prima cijeli broj od 1 do 10.000, a početna vrijednost je 8. Za promjenu kapaciteta treba pauzirati simulaciju, unijeti vrijednost i odabrati **Resetuj** ili **Pokreni simulaciju**. Status prikazuje primijenjeni kapacitet i stvarni broj listova u zadnjem stablu. Pri poređenju kapaciteta 8 i 32 ostali parametri trebaju biti jednaki.

Polje Gravitacija (G) mijenja `Config::gravity` za sve izvedbe. Podrazumijevano je G=1; prihvataju se konačne nenegativne vrijednosti predstavljive u odabranoj preciznosti, uz decimalnu tačku ili naučnu notaciju (npr. `0.5` ili `6.6743e-11`). G=0 isključuje gravitaciono ubrzanje. Polje je zaključano tokom rada; nakon pauziranja novi unos primjenjuje se klikom na Pokreni ili Resetuj, uz ponovno stvaranje početnog stanja. Status prikazuje trenutno primijenjeni G.

3D crtanje koristi Windows GDI i CPU projekciju, bez dodatnih grafičkih biblioteka. Ovo ne dodaje CUDA/GPU solver. Prikazano vrijeme koraka ne uključuje projekciju i crtanje i nije zamjena za odvojeni benchmark. Kamera ima zasebne testove perspektive, rotacije, translacije i odsijecanja nevažećih tačaka.

## Metodologija benchmarka

- `--mode force` ponavlja računanje ubrzanja na zamrznutom ulazu. `--steps` je broj force evaluacija u jednom ponavljanju; CSV `seconds_per_step` je vrijeme jedne evaluacije.
- `--mode simulate` mjeri zadani broj leapfrog koraka. Početna force evaluacija i priprema izlaznih nizova nisu dio vremena koraka; redovne force evaluacije, integracija i validacija ulaza jesu. Sve naredne Barnes-Hut gradnje, sa svojim alokacijama, uključene su u vrijeme u oba režima.
- Podrazumijevano je jedno cijelo zagrijavanje i pet mjerenih ponavljanja. Svako ponavljanje počinje iz istog početnog stanja.
- Prije mjerenja provjerava se sila prema FP64 sekvencijalnoj referenci. CSV `relative_l2` i `max_absolute` odnose se na početni zamrznuti ulaz, ne na konačno stanje različitih putanja.
- Provjera energije, impulsa i checksum računaju se izvan tajmera. U force režimu energijski drift je nula jer nema integracije. Za nultu početnu energiju normalizacija koristi donju granicu 1e-30.
- U vrijeme svakog javnog poziva solvera uključena je O(N) validacija ulaza. Ne tvrdi se da su vremena isključivo unutrašnji kernel.
- CSV čuva stvarni broj niti, traženi broj, seed, parametre modela, blokove, preciznost, ponavljanje, verziju kompajlera, build tip i native opciju.

Kompletna mala CPU serija i obrada:

```powershell
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm all --out results/local --sizes 256 1024 4096 --threads 1 2 4 --repeats 5 --steps 3
python scripts/plot_cpu_results.py results/local/summary.csv
```

Prva skripta koristi samo Python standardnu biblioteku i čuva `raw.csv`, `summary.csv` i `metadata.json` sa tačnim komandama i podacima o sistemu. Druga zahtijeva Matplotlib i pravi PNG/SVG grafikon. Namjerno se ne pokreće N=100.000 i stotinu koraka kao podrazumijevani test.

### Izvještaj za Direct i Barnes–Hut

Ova serija koristi FP32 i sedam ponavljanja po konfiguraciji. Komande se pokreću redom. Za FMM mjerenja pogledati [FMM dokumentaciju](../docs/algoritmi/FMM-CPU.md).

```powershell
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm direct barnes_hut --sizes 512 1024 2048 4096 8192 16384 --threads 1 2 4 --repeats 7 --steps 2 --out results/direct-bh/scaling
python scripts/run_cpu_benchmarks.py --exe build/nbody_bench.exe --algorithm barnes_hut --sizes 4096 --theta 0.2 0.5 0.8 --threads 1 4 --repeats 7 --steps 2 --max-relative-error 0.12 --out results/direct-bh/theta
python scripts/plot_cpu_results.py results/direct-bh/scaling/summary.csv
python scripts/defence_report.py results/direct-bh
```

Graf vremena koristi šest stvarno izmjerenih veličina N i sjenčenje minimum–maksimum; obje ose su logaritamske. OpenMP izvedbe imaju isprekidane linije, različite oznake i broj niti u legendi. `defence_report.py` dodatno pravi grafik skaliranja nitima na najvećem N, odnos vremena i greške za theta seriju te `izvjestaj.md` i samostalan `izvjestaj.html` sa ugrađenim slikama. Izvještaj opisuje ovu FP32 seriju sa navedenim parametrima; za drugačiji eksperiment treba prilagoditi i tekst metodologije. Rezultati ostaju u lokalnom ignorisanom folderu `results/`.

`speedup_vs_sequential` poredi sa osnovnom verzijom istog algoritma. `speedup_vs_matching_serial` za Direct OpenMP koristi `sequential`, za Direct OpenMP + SIMD `simd`, za BH OpenMP `bh_optimized`, za BH OpenMP + SIMD `bh_simd`, za FMM OpenMP `fmm_optimized` i za FMM OpenMP + SIMD `fmm_simd`. CPU efikasnost je taj drugi odnos podijeljen stvarnim brojem niti. Hijerarhijski solveri u oba vremena uključuju pripremu stabla. Ako je u seriji izmjeren Direct, `speedup_vs_direct` koristi njegovo osnovno sekvencijalno vrijeme za isti broj tijela i raspored.

## Provjera ispravnosti

`tests.cpp` sadrži jedanaest scenarija, uključujući zajedničke provjere, Barnes–Hut, FMM i brojanje listova. Isti program pokreće se u FP32 i FP64 buildu.

| Scenario | Šta se provjerava |
| --- | --- |
| Prazan sistem i jedno tijelo | Prazni izlazi i nulto vlastito djelovanje, u svim verzijama. |
| Dva tijela sa poznatim rezultatom | Smjer i iznos ubrzanja za mase 2 i 3; BH list kapaciteta 1 i theta=1 provjeravaju otvaranje roditelja koji sadrži cilj. |
| Jednake pozicije | Za 17 tijela na istom položaju sva ubrzanja moraju ostati nula, bez dijeljenja nulom ili beskonačne podjele stabla. |
| Referenca i paralelizacija | N=33,257, seed=42, oba rasporeda, blokovi 7/19; rezultat prema Direct FP64 referenci, a paralelne verzije dodatno identično na 1 i 4 niti. |
| Kratka simulacija | Deset koraka dt=0.001 za 33 tijela; poređenje sve tri koordinate i brzine sa Direct sekvencijalnom putanjom. |
| BH aproksimacija | N=257, theta=0.5, oba rasporeda; relativna L2 greška ispod 0.01. Skalarne BH izvedbe identične, SIMD redukcije porede se tolerancijom. |
| BH maksimalna dubina | Jedno udaljeno i 32 bliska tijela, list kapaciteta 1, dubina 4; podjela staje na granici i nijedno tijelo nije izgubljeno. |
| BH SIMD listovi | Različite mase, kapaciteti 1/7/8/17/64, dubina 2, theta=0 i 0.5, oba rasporeda; rubovi SIMD vektora, vlastito djelovanje i rezultat na 1/4 niti. |
| FMM aproksimacija | N=513, oba rasporeda, nejednake mase, dva epsilona, aktivni M2L i P2P. Red 6 smanjuje L2 grešku. SIMD odgovara skalarnoj aproksimaciji do tolerancije, a broj niti daje isti rezultat unutar svake varijante. |
| FMM granice | Dubina 1, duplikati, tačan režim i odbijanje parametara izvan dozvoljenih raspona. |
| Broj listova | Provjera broja nepraznih listova koji hijerarhijski solveri prijavljuju za različite kapacitete. |

Zajedničko poređenje i simulacija koriste theta=0 i FMM razdvajanje 0, sa tolerancijom 2e-5 u FP32 i 2e-12 u FP64. Posebni scenariji provjeravaju aproksimacije. CTest pokreće numeričke scenarije, mjerenje sila i kratku simulaciju sa `--algorithm all`.

Performanse se porede skriptom `run_cpu_benchmarks.py` nad istim ulazima i brojem ponavljanja. Numerički scenariji ocjenjuju početna ubrzanja i kratke putanje. Jednostrane aproksimacije u Barnes–Hutu i FMM-u dopuštaju odstupanje ukupnog impulsa.

## Izvori i vlastiti doprinos

Kod je implementiran za ovaj projekat. Fizički model i all-pairs princip odgovaraju pripremljenoj literaturi, posebno Nyland/Harris/Prins, *Fast N-Body Simulation with CUDA*, i Belleman i saradnici, *High performance direct gravitational N-body simulations ... II*. Njihovi GPU rezultati nisu predstavljeni kao naši. GPU tiling iz literature još nije implementiran; sadašnje blokiranje odnosi se na CPU keš i SoA podatke.

Barnes-Hut koristi octree, masu/centar mase i kriterij otvaranja iz pripremljene literature (Barnes i Hut, *A hierarchical O(N log N) force-calculation algorithm*, te Burtscher i Pingali, *An Efficient CUDA Implementation of the Tree-Based Barnes Hut n-Body Algorithm*). Ovdje su implementirane CPU verzije, bez preuzimanja njihovih GPU rezultata.
