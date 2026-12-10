# Lab 4 — H-macierze dla siatki trójwymiarowej: mnożenie przez wektor i przez siebie

Projekt z przedmiotu *Algorytmy macierzowe* (AGH). **Autorzy:** Wiktor Augustyn, Gabriel Wermiński (Grupa 2).

Zadanie 4: macierz o rozmiarze $2^{3k}$ ($k = 2, 3, 4$) opisująca topologię trójwymiarowej siatki z elementów sześciennych
(wiersz = wierzchołek, niezerowe losowe wartości w kolumnach sąsiednich wierzchołków) jest kompresowana rekurencyjną procedurą
z lab 3 (`create_tree`), rysowana rysowaczem z lab 3, a następnie mnożona przez wektor i przez samą siebie bezpośrednio na drzewie H-macierzy.

Macierz: wierzchołek $(x, y, z)$ ma numer $i = x + n y + n^2 z$, $n = 2^k$; $A_{ij} \neq 0$ wtedy i tylko wtedy, gdy wierzchołki
$i$ i $j$ należą do wspólnego elementu sześciennego ($|\Delta x|, |\Delta y|, |\Delta z| \le 1$, razem z samym wierzchołkiem, do 27 niezerowych elementów w wierszu).
Wartości: losowe z $[0.1, 1)$ (generator SplitMix64 z ustalonym ziarnem).

## Struktura katalogu

```text
lab4/
├── Cargo.toml
├── src/
│   ├── matrix/grid.rs          # generator macierzy siatki 3D, generator liczb losowych
│   ├── svd/                    # thin SVD z kontrolą wyniku (robust_thin_svd), metryki
│   ├── tree/
│   │   ├── node.rs, compress.rs, decompress.rs, matvec.rs   # z lab 3
│   │   └── arith.rs            # split_leaf, recompress (QR + SVD), hmatrix_add, hmatrix_mult
│   ├── visual/structure_drawer.rs   # rysowacz z lab 3
│   └── experiments/            # pomiary, wyniki (JSON/CSV), eksport danych do weryfikacji
├── tests/                      # testy generatora i arytmetyki H-macierzy
├── scripts/
│   ├── verify_numpy.py         # weryfikacja w NumPy -> results/numpy_compare.csv
│   ├── verify_octave.m         # weryfikacja w GNU Octave -> results/octave_compare.csv
│   └── plot_times.py           # wykresy czasu i dopasowanie alpha * N^beta
├── results/                    # results.json, cases.csv, fits.csv, *_compare.csv (results/verify/ jest generowane)
└── typst/                      # sprawozdanie (main.typ -> main.pdf) i obrazy
```

## Uruchomienie (z katalogu `lab4/`)

```bash
cargo test --release                        # testy
cargo run --release                         # pomiary (ok. 1 min, kompresja dla k = 4 trwa ok. pół minuty)
python3 scripts/verify_numpy.py             # porównanie z NumPy
octave --no-gui --quiet scripts/verify_octave.m   # porównanie z GNU Octave
python3 scripts/plot_times.py               # wykresy czasu i dopasowanie alpha * N^beta
typst compile typst/main.typ typst/main.pdf # sprawozdanie
```

`cargo run --release --no-export` pomija zapis dużych plików do `results/verify/` (potrzebne tylko skryptom weryfikacyjnym).

## Wyniki (parametry: $r = 4$, $\delta = 10^{-10}$, po dodawaniu/mnożeniu $r_{max} = 8$)

| k | N | CR macierzy | czas $Hx$ | czas gęsty $Ax$ | czas $H \cdot H$ | czas gęsty $A \cdot A$ | $\lVert A^2 - H^2 \rVert_F^2$ |
|---|---|---|---|---|---|---|---|
| 2 | 64   | 0.97× | 6.2 µs   | 2.0 µs   | 7.2 ms | 0.018 ms | 1.0e-25 |
| 3 | 512  | 3.76× | 112.6 µs | 253.8 µs | 195 ms | 1.6 ms   | 1.5e-24 |
| 4 | 4096 | 18.70× | 1.77 ms | 69.3 ms  | 4.45 s | 1.15 s   | 1.5e-23 |

Dopasowanie $t = \alpha N^\beta$: mnożenie przez wektor $\beta \approx 1.36$ (gęste $2.51$), mnożenie przez siebie $\beta \approx 1.55$ (gęste $2.66$).
Pomiary: Apple M1, 16 GB, macOS, Rust 1.94.0, `faer 0.19`. Sprawdzenie w NumPy 2.5.4 i GNU Octave 11.3.0 zgadza się z Rustem do błędu zaokrągleń.

## Uwaga: błąd w `faer`

`Mat::thin_svd()` z `faer 0.19` zwraca dla części bloków z całymi zerowymi wierszami poprawne wartości osobliwe, ale wektory $U$, $V$, które nie odtwarzają bloku.
Dlatego `robust_thin_svd` sprawdza rozkład i w razie niezgodności liczy go dla transpozycji (ok. 0.04% rozkładów dla $k = 4$).
