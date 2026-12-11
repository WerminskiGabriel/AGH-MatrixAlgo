#set page(paper: "a4", margin: 2.3cm)
#set text(lang: "pl", size: 10.5pt)
#set par(justify: true)
#set heading(numbering: "1.")

#show raw.where(block: true): it => block(
  width: 100%,
  stroke: 0.6pt + luma(170),
  fill: luma(250),
  radius: 4pt,
  inset: (x: 12pt, y: 10pt),
  it,
)

#let przedmiot = "Algorytmy macierzowe"
#let grupa = "2"
#let autorzy = (
  (imie: "Wiktor Augustyn"),
  (imie: "Gabriel Wermiński"),
)

#align(center)[
  #text(size: 12pt)[#przedmiot]
  #v(0.5em)
  #text(size: 19pt, weight: "bold")[Sprawozdanie – Ćwiczenie 4]
  #v(0.3em)
  #text(size: 14pt)[Macierze hierarchiczne dla siatki trójwymiarowej: kompresja, mnożenie przez wektor i mnożenie przez siebie]
]

#v(0.8em)
#line(length: 100%)
#v(0.4em)

#grid(
  columns: (1fr, 1fr),
  gutter: 1em,
  [
    *Autorzy:* \
    #for a in autorzy [
      #a.imie \
    ]
  ],
  align(right)[
    *Grupa:* #grupa \
    *Data:* #datetime(year: 2026, month: 12, day: 10).display("[day].[month].[year]")
  ],
)

#v(0.4em)
#line(length: 100%)
#v(0.8em)

#outline()
#v(1em)

#let algo-box(title, body) = figure(
  kind: "algorithm",
  supplement: [Algorytm],
  caption: title,
  block(
    width: 100%,
    stroke: 0.6pt + luma(170),
    fill: luma(250),
    radius: 4pt,
    inset: (x: 14pt, y: 11pt),
    align(left)[
      #set par(leading: 0.68em, justify: false)
      #set text(size: 9.8pt)
      #body
    ],
  ),
)

#let ind(level) = h(level * 1.4em)

#let wykres(plik, opis) = figure(
  image(plik, width: 95%),
  caption: opis,
)

= Wstęp i specyfikacja techniczna

Celem czwartego ćwiczenia jest wykorzystanie rekurencyjnej kompresji do postaci *macierzy hierarchicznej (H-macierzy)* z ćwiczenia 3 dla macierzy rzadkiej, opisującej topologię trójwymiarowej siatki, oraz wykonanie na skompresowanej macierzy operacji arytmetycznych bez jej dekompresji.

Zrealizowano następujące zadania:
1. *Generacja macierzy:* macierz o rozmiarze $N = 2^(3k) = 2^k dot 2^k dot 2^k$ dla $k = 2, 3, 4$ (czyli $64$, $512$ i $4096$) opisująca siatkę zbudowaną z elementów sześciennych: wiersz odpowiada wierzchołkowi, a niezerowe, losowe wartości stoją w kolumnach sąsiednich wierzchołków.
2. *Kompresja:* ta sama procedura rekurencyjna (`CreateTree`, `CompressMatrix`) co w ćwiczeniu 3.
3. *Rysowanie:* struktura skompresowanej macierzy narysowana rysowaczem z ćwiczenia 3.
4. *Mnożenie przez wektor:* $y = H x$ wykonane bezpośrednio na drzewie.
5. *Mnożenie macierzy przez siebie:* $H^2 = H dot H$ wykonane na drzewach, z dodawaniem skompresowanych macierzy i ponowną kompresją sum niskorządowych.
6. *Pomiary i dopasowanie $alpha N^beta$:* czasy obu mnożeń dla trzech rozmiarów oraz złożoność eksperymentalna.
7. *Weryfikacja:* dekonstrukcja macierzy gęstej z macierzy skompresowanej, porównanie wyników mnożenia ($||A x - H x||^2$ oraz $||A^2 - H^2||_F^2$) oraz niezależna kontrola w NumPy i GNU Octave.

== Język implementacji oraz parametry sprzętowe

Obliczenia wykonano w języku kompilowanym *Rust* (`rustc 1.94.0`, profil `--release` z `opt-level = 3`, `lto = "fat"`), z użyciem biblioteki `faer 0.19` (SVD, QR i mnożenie macierzy gęstych). Do generacji liczb losowych użyto własnego generatora SplitMix64 z ustalonym ziarnem, więc wszystkie wyniki są powtarzalne.

*Parametry platformy testowej:*
- *Procesor:* Apple M1 (4 rdzenie wydajne i 4 energooszczędne).
- *Pamięć operacyjna:* $16$ GB.
- *System operacyjny:* macOS 26.2.
- *Oprogramowanie weryfikujące:* NumPy 2.5.4, GNU Octave 11.3.0.

Wszystkie pomiary czasu w tym sprawozdaniu pochodzą z tej platformy.

= Macierz opisująca siatkę trójwymiarową

Siatka ma $n = 2^k$ wierzchołków wzdłuż każdej osi, czyli $n^3 = 2^(3k)$ wierzchołków łącznie. Wierzchołek $(x, y, z)$, gdzie $x, y, z in {0, dots, n - 1}$, ma numer
$ i = x + n y + n^2 z . $
Macierz $A in RR^(N times N)$, $N = n^3$, ma niezerowy element $A_(i j)$ wtedy i tylko wtedy, gdy wierzchołki $i$ oraz $j$ należą do wspólnego elementu sześciennego, czyli
$ |x_i - x_j| <= 1, quad |y_i - y_j| <= 1, quad |z_i - z_j| <= 1 . $
Każdy wiersz ma więc niezerowe elementy w kolumnie samego wierzchołka i w kolumnach jego sąsiadów (do $26$ sąsiadów w głębi siatki, mniej na brzegu). Wartości niezerowych elementów są losowe, z rozkładu jednostajnego na $[0.1, 1)$.

Liczba niezerowych elementów wynika z niezależności osi: dla jednej osi liczba par $(i, j)$ spełniających $|i - j| <= 1$ wynosi $n + 2(n - 1) = 3n - 2$, więc
$ "nnz" = (3n - 2)^3 . $
Zgadza się to z wynikami generatora (tabela poniżej, sprawdza to też test `tests/test_grid.rs`).

#figure(
  caption: [Parametry wygenerowanych macierzy.],
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (center, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [$k$], [$n = 2^k$], [$N = 2^(3k)$], [nnz], [Wypełnienie], [Macierz gęsta [KB]],
    [2], [4], [64], [$1 thin 000$], [$24.41%$], [$32.0$],
    [3], [8], [512], [$10 thin 648$], [$4.06%$], [$2 thin 048$],
    [4], [16], [$4 thin 096$], [$97 thin 336$], [$0.58%$], [$131 thin 072$],
  )
)

Przy numeracji leksykograficznej niezerowe elementy leżą w paśmie o szerokości rzędu $n^2 + n + 1$ wokół przekątnej, a wzdłuż przekątnej tworzą się trzy rodziny pasm: odległe o $1$, o $n$ i o $n^2$. Wszystko poza tym pasmem to bloki zerowe, które H-macierz zapisuje bez żadnej pamięci.

= Opis teoretyczny i pseudokod algorytmów

Struktura drzewa (`HNode`: liść zerowy, liść niskorządowy $U V$ lub węzeł wewnętrzny z czterema synami) oraz procedury `CreateTree` i `CompressMatrix` są takie same jak w ćwiczeniu 3. Poniżej zestawiono je w postaci używanej w tym ćwiczeniu, a następnie opisano nowe operacje.

== Kompresja macierzy (ćwiczenie 3)

#algo-box([Rekurencyjna budowa drzewa macierzy hierarchicznej (`CreateTree`)])[
  *Wejście:* macierz $A in RR^(N times N)$, zakresy indeksów wierszy $[t_("min"), t_("max"))$ oraz kolumn $[s_("min"), s_("max"))$, maksymalny dopuszczalny rząd liścia $r in NN_+$, próg tolerancji wartości osobliwych $delta > 0$ \
  *Wyjście:* korzeń poddrzewa $v$ reprezentujący skompresowany blok $A(t_("min"):t_("max"), s_("min"):s_("max"))$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"CreateTree"(A, t_("min"), t_("max"), s_("min"), s_("max"), r, delta)$: \
  #ind(1) *1.* Wyznacz wymiary bieżącego podbloku: $m <- t_("max") - t_("min")$ oraz $n <- s_("max") - s_("min")$. \
  #ind(1) *2.* *Jeżeli* podblok jest zerowy ($max_(i, j) |A(t_("min") + i, s_("min") + j)| < 10^(-12)$), *wówczas:* \
  #ind(2) Utwórz liść zerowy $v$: $v."rank" <- 0$, $v."sons" <- emptyset$, $v."size" <- (m, n)$ i *zwróć* $v$. \
  #ind(1) *3.* Wyznacz rozkład thinSVD podbloku: \
  #ind(2) $(U, D, V) <- "thinSVD"(A(t_("min"):t_("max"), s_("min"):s_("max")))$, gdzie $U in RR^(m times p)$, $V in RR^(n times p)$, $D = "diag"(sigma_1, dots, sigma_p)$, $p = min(m, n)$. \
  #ind(1) *4.* Sprawdź warunek dopuszczalności (*admissibility condition*): \
  #ind(2) *Jeżeli* $min(m, n) <= r$ *lub* $sigma_(r+1) < delta$ (gdy $min(m, n) > r$) *lub* $min(m, n) <= 2$, *wówczas:* \
  #ind(3) $v <- "CompressMatrix"(t_("min"), t_("max"), s_("min"), s_("max"), U, D, V, r, delta)$ \
  #ind(3) *Zwróć* liść skompresowany $v$. \
  #ind(1) *5.* *W przeciwnym razie* (blok niedopuszczalny – podział rekurencyjny na 4 ćwiartki): \
  #ind(2) Wyznacz punkty podziału: $t_("mid") <- t_("min") + floor(m slash 2)$ oraz $s_("mid") <- s_("min") + floor(n slash 2)$: \
  #ind(3) $A(t_("min"):t_("max"), s_("min"):s_("max")) = mat(delim: "(", A_(11), A_(12); A_(21), A_(22))$ \
  #ind(2) Utwórz węzeł wewnętrzny $v$ i wywołaj rekurencyjnie procedurę dla 4 potomków: \
  #ind(3) #grid(
    columns: (1fr, 1fr),
    row-gutter: 0.45em,
    column-gutter: 1em,
    [$v_(11) <- "CreateTree"(A, t_("min"), t_("mid"), s_("min"), s_("mid"), r, delta)$],
    [$v_(12) <- "CreateTree"(A, t_("min"), t_("mid"), s_("mid"), s_("max"), r, delta)$],
    [$v_(21) <- "CreateTree"(A, t_("mid"), t_("max"), s_("min"), s_("mid"), r, delta)$],
    [$v_(22) <- "CreateTree"(A, t_("mid"), t_("max"), s_("mid"), s_("max"), r, delta)$],
  )
  #ind(2) Przypisz synów: $v."sons" <- (v_(11), v_(12), v_(21), v_(22))$, $v."size" <- (m, n)$. \
  #ind(2) *Zwróć* węzeł wewnętrzny $v$.
]

#v(0.5em)

#algo-box([Kompresja dopuszczalnego podbloku macierzy do liścia SVD (`CompressMatrix`)])[
  *Wejście:* zakresy indeksów $[t_("min"), t_("max"))$, $[s_("min"), s_("max"))$, czynniki rozkładu $(U, D, V)$, maksymalny rząd $r$, próg $delta$ \
  *Wyjście:* skompresowany węzeł liścia $v$ przechowujący macierze czynnikowe rzędu $k <= r$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"CompressMatrix"(t_("min"), t_("max"), s_("min"), s_("max"), U, D, V, r, delta)$: \
  #ind(1) *1.* Przyjmij wymiary $m <- t_("max") - t_("min")$, $n <- s_("max") - s_("min")$ oraz wektor wartości osobliwych $sigma <- "diag"(D)$. \
  #ind(1) *2.* *Jeżeli* największa wartość osobliwa $sigma_1 < min(delta, 10^(-12))$, *wówczas:* \
  #ind(2) Utwórz liść zerowy $v$: $v."rank" <- 0$, $v."sons" <- emptyset$, $v."size" <- (m, n)$ i *zwróć* $v$. \
  #ind(1) *3.* Wyznacz efektywny rząd aproksymacji: $k <- min(r, min(m, n))$. \
  #ind(1) *4.* Utwórz nowy liść niskorządowy $v$ i zapisz pierwszych $k$ składowych rozkładu: \
  #ind(2) $v."rank" <- k, quad v."singular_values" <- (sigma_1, dots, sigma_k)$ \
  #ind(2) $v.U <- U(:, 1:k) in RR^(m times k)$ \
  #ind(2) $v.V <- "diag"(sigma_1, dots, sigma_k) dot V(:, 1:k)^T in RR^(k times n)$ \
  #ind(2) $v."sons" <- emptyset, quad v."size" <- (m, n)$ \
  #ind(1) *5.* *Zwróć* liść $v$.
]

W ćwiczeniu 4 użyto parametrów $r = 4$ oraz $delta = 10^(-10)$. Ponieważ elementy macierzy są rzędu jedności, tak mały próg oznacza, że blok jest uznany za niskorządowy tylko wtedy, gdy jego rząd numeryczny nie przekracza $r$. Kompresja jest więc, aż do błędów zaokrągleń, bezstratna: zyskujemy na blokach zerowych i na blokach o niskim rzędzie, a nie na odrzucaniu istotnych wartości osobliwych. Dzięki temu mnożenie na drzewach można porównać z mnożeniem macierzy gęstych z dokładnością rzędu błędu maszynowego.

== Mnożenie macierzy skompresowanej przez wektor

Dla liścia niskorządowego $U V$ (gdzie $V$ ma już wmnożone wartości osobliwe) iloczyn z wektorem liczymy w kolejności $U (V x)$. Najpierw powstaje wektor $z = V x$ o długości $k$ (koszt $O(k n)$), a potem $U z$ (koszt $O(k m)$), więc cały liść kosztuje $O(k (m + n))$ zamiast $O(m n)$ dla bloku gęstego.

#algo-box([Mnożenie H-macierzy przez wektor (`MatVec`)])[
  *Wejście:* węzeł $v$ reprezentujący blok $H(t_("min"):t_("max"), s_("min"):s_("max"))$, wektor $x in RR^N$, akumulator $y in RR^N$ (początkowo zerowy) \
  *Wyjście:* $y <- y + H x$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"MatVec"(v, x, y)$: \
  #ind(1) *1.* *Jeżeli* $v$ jest liściem zerowym, *wówczas zakończ*. \
  #ind(1) *2.* *Jeżeli* $v$ jest liściem niskorządowym rzędu $k$, *wówczas:* \
  #ind(2) $z <- v.V dot x(s_("min"):s_("max")) in RR^k$ \
  #ind(2) $y(t_("min"):t_("max")) <- y(t_("min"):t_("max")) + v.U dot z$ \
  #ind(1) *3.* *W przeciwnym razie* (węzeł wewnętrzny z synami $v."sons"$): \
  #ind(2) Dla każdego syna $w in v."sons"$ wywołaj $"MatVec"(w, x, y)$.
]

W stosunku do zapisu z wykładu ($x$ dzielone na połowy, a wyniki sklejane w kolumnę) przekazujemy cały wektor wraz z globalnymi indeksami i dodajemy wyniki do wspólnego $y$. Daje to te same operacje bez kopiowania części wektora.

== Dodawanie i mnożenie macierzy skompresowanych

Suma dwóch liści niskorządowych $U_1 V_1 + U_2 V_2 = [U_1 thin U_2] thin [V_1; V_2]$ ma rząd do $k_1 + k_2$, dlatego po każdym dodaniu wykonujemy ponowną, stratną kompresję (`Recompress`, `rSVDofCompressed` z wykładu). Robi się to bez tworzenia macierzy gęstej: obie macierze czynnikowe poddaje się rozkładowi QR, a rozkład SVD liczy się dla małej macierzy rdzeniowej.

#algo-box([Ponowna kompresja iloczynu czynników (`Recompress` / `rSVDofCompressed`)])[
  *Wejście:* czynniki $U in RR^(m times s)$, $V in RR^(s times n)$, maksymalny rząd $r_max$, próg $delta_t$ \
  *Wyjście:* liść zerowy albo liść niskorządowy rzędu $k <= r_max$ przybliżający $U V$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"Recompress"(U, V, r_max, delta_t)$: \
  #ind(1) *1.* *Jeżeli* $s = 0$, *wówczas zwróć* liść zerowy. \
  #ind(1) *2.* Rozkłady QR czynników: $U = Q_U R_U$ oraz $V^T = Q_V R_V$. \
  #ind(1) *3.* Utwórz małą macierz rdzeniową: $C <- R_U R_V^T$ (rozmiar rzędu $s times s$). \
  #ind(1) *4.* $(tilde(U), Sigma, tilde(V)) <- "thinSVD"(C)$, $Sigma = "diag"(sigma_1, dots)$. \
  #ind(1) *5.* Wyznacz efektywny rząd: $k <- \#\{i : sigma_i >= delta_t,\, i <= r_max\}$ (lub $0$, gdy żadna wartość nie spełnia warunku). \
  #ind(1) *6.* *Jeżeli* $k = 0$, *wówczas zwróć* liść zerowy. \
  #ind(1) *7.* *Zwróć* liść: \
  #ind(2) $U_("new") <- Q_U tilde(U)(:, 1:k) in RR^(m times k)$ \
  #ind(2) $V_("new") <- "diag"(sigma_1, dots, sigma_k) dot tilde(V)(:, 1:k)^T dot Q_V^T in RR^(k times n)$.
]

#v(0.5em)

#algo-box([Rozbicie liścia na cztery ćwiartki (`SplitLeaf`)])[
  *Wejście:* liść niskorządowy $v = U V$ o rozmiarze $m times n$ i rzędzie $k$ \
  *Wyjście:* cztery liście tego samego rzędu odpowiadające ćwiartkom bloku \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"SplitLeaf"(v)$: \
  #ind(1) *1.* Podziel czynniki: $U = mat(delim: "(", U'; U'')$ (wiersze) oraz $V = [V' thin V'']$ (kolumny), gdzie $U' in RR^(floor(m slash 2) times k)$. \
  #ind(1) *2.* *Zwróć* cztery liście: $U' V'$, $U' V''$, $U'' V'$, $U'' V''$ (operacja dokładna – tylko przepisanie fragmentów).
]

#v(0.5em)

#algo-box([Dodawanie H-macierzy (`HAdd`)])[
  *Wejście:* węzły $v$, $w$ o tym samym podziale blokowym, parametry truncacji $(r_max, delta_t)$ \
  *Wyjście:* węzeł reprezentujący $v + w$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"HAdd"(v, w)$: \
  #ind(1) *1.* *Jeżeli* $v$ jest zerowy, *wówczas zwróć* $w$; *jeżeli* $w$ jest zerowy, *wówczas zwróć* $v$. \
  #ind(1) *2.* *Jeżeli* $v$ i $w$ są liśćmi niskorządowymi, *wówczas:* \
  #ind(2) *Zwróć* $"Recompress"([v.U thin w.U], [v.V; w.V], r_max, delta_t)$. \
  #ind(1) *3.* *Jeżeli* dokładnie jeden z węzłów jest liściem, *wówczas* zamień go na węzeł wewnętrzny: $"SplitLeaf"$. \
  #ind(1) *4.* Dla obu węzłów wewnętrznych: $c_(i j) <- "HAdd"(v_(i j), w_(i j))$ dla $i, j in {1, 2}$. \
  #ind(1) *5.* *Jeżeli* wszystkie $c_(i j)$ są zerowe, *wówczas zwróć* liść zerowy, *w przeciwnym razie* węzeł wewnętrzny z synami $c_(i j)$.
]

#v(0.5em)

#algo-box([Mnożenie H-macierzy (`HMult`)])[
  *Wejście:* węzły $v$, $w$ o tym samym podziale blokowym, parametry truncacji $(r_max, delta_t)$ \
  *Wyjście:* węzeł reprezentujący $v dot w$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"HMult"(v, w)$: \
  #ind(1) *1.* *Jeżeli* $v$ lub $w$ jest zerowy, *wówczas zwróć* liść zerowy. \
  #ind(1) *2.* *Jeżeli* $v = U_1 V_1$ i $w = U_2 V_2$ są liśćmi, *wówczas:* \
  #ind(2) $M <- V_1 U_2 in RR^(k_1 times k_2)$ \
  #ind(2) *Jeżeli* $k_1 <= k_2$, *wówczas* $(U, V) <- (U_1, M V_2)$, *w przeciwnym razie* $(U, V) <- (U_1 M, V_2)$ \
  #ind(2) *Zwróć* $"Recompress"(U, V, r_max, delta_t)$. \
  #ind(1) *3.* *Jeżeli* dokładnie jeden z węzłów jest liściem, *wówczas* zamień go na węzeł wewnętrzny: $"SplitLeaf"$. \
  #ind(1) *4.* Dla obu węzłów wewnętrznych i $i, j in {1, 2}$: \
  #ind(2) $c_(i j) <- "HAdd"("HMult"(v_(i 1), w_(1 j)), "HMult"(v_(i 2), w_(2 j)))$. \
  #ind(1) *5.* *Jeżeli* wszystkie $c_(i j)$ są zerowe, *wówczas zwróć* liść zerowy, *w przeciwnym razie* węzeł wewnętrzny z synami $c_(i j)$.
]

Iloczyn dwóch liści ma rząd co najwyżej $min(k_1, k_2)$, ponieważ $U_1 (V_1 U_2) V_2$ zawiera środkową macierz $k_1 times k_2$. Pierwszy etap ($V_1 U_2$) kosztuje $O(k_1 k_2 p)$, gdzie $p$ jest wymiarem wspólnym, a nie $O(m p n)$. Ponieważ w tym ćwiczeniu mnożymy macierz przez samą siebie, oba węzły pochodzą z tego samego drzewa i mają identyczny podział, więc rozmiary bloków zawsze do siebie pasują (bloki są kwadratowe, dzielone na połowy).

W obu operacjach użyto $r_max = 8$ oraz $delta_t = 10^(-10)$. Wartość $r_max$ jest większa niż rząd $r = 4$ użyty przy kompresji, ponieważ sumy iloczynów liści mogą mieć rząd większy od $r$, a nie chcemy go sztucznie obcinać.

= Najważniejsze fragmenty kodu źródłowego (Rust)

== Generacja macierzy siatki

```rust
pub fn generate_grid_matrix(k: u32, seed: u64) -> Mat<f64> {
    let n = 1usize << k;
    let size = grid_size(k);
    let mut rng = Rng::new(seed);
    let mut a = Mat::<f64>::zeros(size, size);

    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let row = vertex_index(n, x, y, z);
                for dz in -1i64..=1 {
                    for dy in -1i64..=1 {
                        for dx in -1i64..=1 {
                            let (nx, ny, nz) = (x as i64 + dx, y as i64 + dy, z as i64 + dz);
                            let inside = |c: i64| c >= 0 && c < n as i64;
                            if inside(nx) && inside(ny) && inside(nz) {
                                let col = vertex_index(n, nx as usize, ny as usize, nz as usize);
                                a.write(row, col, 0.1 + 0.9 * rng.next_f64());
                            }
                        }
                    }
                }
            }
        }
    }
    a
}
```

== Mnożenie przez wektor (`hmatrix_matvec`)

```rust
pub fn hmatrix_matvec(node: &HNode, x: &[f64], y: &mut [f64], flops: &mut u64) {
    match &node.kind {
        HNodeKind::Zero => {}
        HNodeKind::Leaf { rank, u, v, .. } => {
            let (m, n, k) = (node.nrows(), node.ncols(), *rank);
            if k == 0 {
                return;
            }
            let mut z = vec![0.0; k];
            for p in 0..k {
                let mut sum = 0.0;
                for j in 0..n {
                    sum += v[p * n + j] * x[node.s_min + j];
                }
                z[p] = sum;
            }
            *flops += (k * (2 * n - 1)) as u64;

            for i in 0..m {
                let mut sum = 0.0;
                for p in 0..k {
                    sum += u[i * k + p] * z[p];
                }
                y[node.t_min + i] += sum;
            }
            *flops += (m * (2 * k)) as u64;
        }
        HNodeKind::Internal { children } => {
            for child in children.iter() {
                hmatrix_matvec(child, x, y, flops);
            }
        }
    }
}
```

== Ponowna kompresja sumy czynników (`recompress`)

```rust
pub fn recompress(
    t_min: usize, t_max: usize, s_min: usize, s_max: usize,
    u: &Mat<f64>, v: &Mat<f64>, trunc: TruncParams,
) -> HNode {
    let (m, n, s) = (t_max - t_min, s_max - s_min, u.ncols());
    if s == 0 {
        return HNode::zero(t_min, t_max, s_min, s_max);
    }

    let vt = v.transpose().to_owned();
    let qr_u = u.qr();
    let qr_v = vt.qr();
    let (q_u, r_u) = (qr_u.compute_thin_q(), qr_u.compute_thin_r());
    let (q_v, r_v) = (qr_v.compute_thin_q(), qr_v.compute_thin_r());

    let core = &r_u * r_v.transpose();
    let svd = robust_thin_svd(&core);
    let (sigma, u_c, v_c) = (&svd.s, &svd.u, &svd.v);

    let mut k = 0;
    while k < sigma.len() && k < trunc.max_rank && sigma[k] >= trunc.delta {
        k += 1;
    }
    if k == 0 {
        return HNode::zero(t_min, t_max, s_min, s_max);
    }

    let u_new = &q_u * u_c.submatrix(0, 0, u_c.nrows(), k);
    let v_core = Mat::from_fn(k, v_c.nrows(), |p, j| sigma[p] * v_c.read(j, p));
    let v_new = &v_core * q_v.transpose();
    // ... zapis u_new (m x k) i v_new (k x n) do liścia o rzędzie k
}
```

== Mnożenie dwóch H-macierzy (`hmatrix_mult`)

```rust
pub fn hmatrix_mult(a: &HNode, b: &HNode, trunc: TruncParams) -> HNode {
    let (t_min, t_max, s_min, s_max) = (a.t_min, a.t_max, b.s_min, b.s_max);
    match (&a.kind, &b.kind) {
        (HNodeKind::Zero, _) | (_, HNodeKind::Zero) => HNode::zero(t_min, t_max, s_min, s_max),
        (HNodeKind::Leaf { rank: ka, u: ua, v: va, .. },
         HNodeKind::Leaf { rank: kb, u: ub, v: vb, .. }) => {
            let (m, p, n) = (a.nrows(), a.ncols(), b.ncols());
            let (ka, kb) = (*ka, *kb);
            let v_a = mat_from_rows(va, ka, p);
            let u_b = mat_from_rows(ub, p, kb);
            let middle = &v_a * &u_b;
            let (u_fac, v_fac) = if ka <= kb {
                let v_b = mat_from_rows(vb, kb, n);
                (mat_from_rows(ua, m, ka), &middle * &v_b)
            } else {
                let u_a = mat_from_rows(ua, m, ka);
                (&u_a * &middle, mat_from_rows(vb, kb, n))
            };
            recompress(t_min, t_max, s_min, s_max, &u_fac, &v_fac, trunc)
        }
        (HNodeKind::Internal { children: ca }, HNodeKind::Internal { children: cb }) => {
            let block = |i: usize, j: usize| {
                let first = hmatrix_mult(&ca[2 * i], &cb[j], trunc);
                let second = hmatrix_mult(&ca[2 * i + 1], &cb[2 + j], trunc);
                hmatrix_add(&first, &second, trunc)
            };
            collapse(t_min, t_max, s_min, s_max, [block(0, 0), block(0, 1), block(1, 0), block(1, 1)])
        }
        (HNodeKind::Leaf { .. }, HNodeKind::Internal { .. }) => {
            hmatrix_mult(&split_into_internal(a), b, trunc)
        }
        (HNodeKind::Internal { .. }, HNodeKind::Leaf { .. }) => {
            hmatrix_mult(a, &split_into_internal(b), trunc)
        }
    }
}
```

== Rozkład SVD z kontrolą wyniku (`robust_thin_svd`)

W trakcie ćwiczenia okazało się, że dla niektórych bloków macierzy rzadkiej (na przykład bloków z całymi zerowymi wierszami) `thin_svd` z biblioteki `faer 0.19` zwraca poprawne wartości osobliwe, ale wektory osobliwe $U$ i $V$, które nie odtwarzają bloku (rekonstrukcja $U Sigma V^T$ różniła się od bloku o rząd jedności, choć macierze $U$ i $V$ były ortogonalne). Dla gęstego obrazu z ćwiczenia 3 problem się nie ujawnił. Dlatego każdy rozkład jest sprawdzany, a w razie niezgodności liczony jest rozkład transpozycji ($A^T = U' Sigma V'^T$ daje $A = V' Sigma U'^T$):

```rust
pub fn robust_thin_svd(a: &Mat<f64>) -> Svd {
    let first = from_faer(a);
    if is_consistent(a, &first) {
        return first;
    }
    let t = from_faer(&a.transpose().to_owned());
    let swapped = Svd { u: t.v, s: t.s, v: t.u };
    assert!(is_consistent(a, &swapped));
    swapped
}
```

Warunek `is_consistent` wymaga, by $||A - U Sigma V^T||_F^2 <= 10^(-20) ||A||_F^2$. Dla $k = 4$ pierwszy wynik `faer` był błędny w $506$ z $1.4$ mln rozkładów (około $0.04%$), dla $k = 3$ w $91$ z $59.6$ tys., dla $k = 2$ w $11$ z $2$ tys. W każdym z tych przypadków rozkład transpozycji był poprawny. Koszt sprawdzenia mieści się w czasie kompresji podanym w wynikach.

= Wyniki eksperymentalne

== Struktura skompresowanej macierzy

Rysowacz z ćwiczenia 3 rysuje ramki wszystkich bloków; bloki zerowe są jasnoszare, a liście niskorządowe mają pasy $U$ i $V$ o grubości proporcjonalnej do rzędu.

#grid(
  columns: (1fr, 1fr, 1fr),
  gutter: 0.6em,
  figure(image("imgs/grid_k2_A.png", width: 100%), caption: [$k = 2$, $N = 64$]),
  figure(image("imgs/grid_k3_A.png", width: 100%), caption: [$k = 3$, $N = 512$]),
  figure(image("imgs/grid_k4_A.png", width: 100%), caption: [$k = 4$, $N = 4096$]),
)

#align(center)[#text(size: 9.5pt)[Struktura skompresowanej macierzy $H$.]]

Przy $k = 2$ pasmo niezerowych elementów zajmuje prawie całą macierz, więc prawie nie ma bloków zerowych i H-macierz niczego nie oszczędza. Wraz z $k$ pasmo robi się coraz węższe względem rozmiaru macierzy: dla $k = 4$ widać trzy rodziny pasm (odległości $1$, $n$ i $n^2$ od przekątnej) i duże, puste bloki poza nimi.

#figure(
  caption: [Wyniki kompresji ($r = 4$, $delta = 10^(-10)$).],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto),
    align: (center, right, right, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [$k$], [$N$], [Dane [KB]], [CR], [Głębokość], [Liście niskorz.], [Liście zerowe], [Czas [s]],
    [2], [64], [$33.1$], [$0.97 times$], [5], [100], [6], [$0.004$],
    [3], [512], [$544.5$], [$3.76 times$], [8], [$1 thin 936$], [552], [$0.18$],
    [4], [4096], [$7 thin 009$], [$18.70 times$], [11], [$21 thin 160$], [$3 thin 102$], [$34.7$],
  )
)

Dane to liczba zapisanych wartości `f64` (macierze $U$, $V$ i wartości osobliwe liści) razy $8$ B, a CR to stosunek rozmiaru macierzy gęstej do rozmiaru danych. Dla $k = 2$ macierz jest prawie gęsta ($24%$ niezerowych elementów) i zapis hierarchiczny jest nieco większy od gęstego ($"CR" < 1$), ponieważ liść $4 times 4$ rzędu $4$ wymaga $4 dot 8 + 4 = 36$ liczb zamiast $16$. Dla $k = 4$ macierz zajmuje $7.0$ MB zamiast $128$ MB. Czas kompresji rośnie szybko, bo w każdym węźle liczony jest pełny rozkład SVD (dla korzenia macierzy $4096 times 4096$ jest to około $10^(12)$ operacji). Błąd dekompresji $||A - tilde(A)||_F$ wynosi odpowiednio $3.2 dot 10^(-14)$, $7.3 dot 10^(-14)$ i $2.2 dot 10^(-13)$.

== Mnożenie macierzy skompresowanej przez wektor

Wektor $x$ ma losowe elementy z $[-1, 1)$. Zgodnie z poleceniem z macierzy skompresowanej odtworzono macierz gęstą $tilde(A)$ (`decompress_hmatrix`) i porównano wyniki mnożenia przez wektor w postaci sumy kwadratów różnic $sum_i (tilde(A) x - H x)_i^2$. Dodatkowo podano porównanie z oryginalną macierzą $A$ (bo kompresja dla $delta = 10^(-10)$ jest praktycznie bezstratna) oraz wyniki liczone niezależnie w NumPy i GNU Octave.

#figure(
  caption: [Zgodność $H x$ z mnożeniem macierzy gęstych: $sum_i (A x - H x)_i^2$.],
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (center, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [$k$], [$N$], [$tilde(A)$ (dekompresja), Rust], [$A$, Rust], [$A$, NumPy], [$A$, Octave],
    [2], [64], [$5.9 dot 10^(-30)$], [$2.4 dot 10^(-28)$], [$2.3 dot 10^(-28)$], [$2.4 dot 10^(-28)$],
    [3], [512], [$1.0 dot 10^(-28)$], [$2.1 dot 10^(-27)$], [$2.0 dot 10^(-27)$], [$2.1 dot 10^(-27)$],
    [4], [4096], [$8.8 dot 10^(-28)$], [$1.6 dot 10^(-26)$], [$1.6 dot 10^(-26)$], [$1.6 dot 10^(-26)$],
  )
)

Wszystkie wartości odpowiadają błędom zaokrągleń `f64` ($epsilon approx 2.2 dot 10^(-16)$) przy $N$ składnikach. Mnożenie przez wektor na drzewie daje więc ten sam wynik co mnożenie macierzy gęstej, a wynik zgadza się w trzech niezależnych środowiskach.

#wykres(
"imgs/matvec_time.png",
[Czas mnożenia macierzy przez wektor w funkcji rozmiaru $N = 2^(3k)$ (skala logarytmiczna) wraz z dopasowaniem $alpha N^beta$.],
)

#figure(
  caption: [Czasy mnożenia przez wektor i dopasowanie $t = alpha N^beta$ (regresja liniowa w skali log-log).],
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (center, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [$k$], [$N$], [H-macierz [$mu$s]], [Gęsta [$mu$s]], [Przyspieszenie], [FLOPs ($H$ / gęsta)],
    [2], [64], [$6.2$], [$2.0$], [$0.33 times$], [$7.3 dot 10^3$ / $8.2 dot 10^3$],
    [3], [512], [$112.6$], [$253.8$], [$2.3 times$], [$1.2 dot 10^5$ / $5.2 dot 10^5$],
    [4], [4096], [$1 thin 769$], [$69 thin 259$], [$39.1 times$], [$1.5 dot 10^6$ / $3.4 dot 10^7$],
    [], [], [$beta = 1.36$], [$beta = 2.51$], [], [],
  )
)

*Złożoność eksperymentalna.* Dla H-macierzy $t approx 2.2 dot 10^(-2) thin N^(1.36)$ $mu$s, a dla macierzy gęstej $t approx 5.1 dot 10^(-5) thin N^(2.51)$ $mu$s. Dla macierzy gęstej teoretyczny wykładnik wynosi $2$; zmierzone $2.5$ jest prawdopodobnie skutkiem tego, że macierz $4096 times 4096$ (128 MB) przestaje mieścić się w pamięci podręcznej (nie sprawdzano tego osobno). Dla H-macierzy czas jest proporcjonalny do liczby zapisanych liczb (każdą liczbę mnożymy raz), a ta rośnie jak $N^(1.2) - N^(1.35)$ ($4240$, $69 thin 696$, $897 thin 184$ liczb). Teoretyczna złożoność $O(N log N)$ dotyczy macierzy, których bloki poza przekątną mają niski rząd. Tu nie jest to prawdą, bo losowe wartości w paśmie dają bloki o pełnym rzędzie. Pasmo szerokości $approx N^(2 slash 3)$ trzeba zapisać w niemal całości. Dopasowanie opiera się tylko na trzech punktach, więc daje jedynie przybliżony wykładnik.

== Mnożenie macierzy skompresowanej przez samą siebie

Wynik $H^2$ jest ponownie H-macierzą. Dla porównania macierz $A^2$ policzono gęsto (mnożenie macierzy w `faer`), a $H^2$ zdekompresowano i obliczono $||A^2 - H^2||_F^2 = sum_(i, j) (A^2_(i j) - H^2_(i j))^2$.

#grid(
  columns: (1fr, 1fr, 1fr),
  gutter: 0.6em,
  figure(image("imgs/grid_k2_A2.png", width: 100%), caption: [$k = 2$, $N = 64$]),
  figure(image("imgs/grid_k3_A2.png", width: 100%), caption: [$k = 3$, $N = 512$]),
  figure(image("imgs/grid_k4_A2.png", width: 100%), caption: [$k = 4$, $N = 4096$]),
)

#align(center)[#text(size: 9.5pt)[Struktura macierzy $H^2$ (iloczynu skompresowanej macierzy przez siebie).]]

Pasmo niezerowych elementów jest dwa razy szersze niż w $H$ ($A^2$ łączy wierzchołki odległe o dwie krawędzie), dlatego macierz $H^2$ zajmuje więcej pamięci niż $H$.

#figure(
  caption: [Wyniki mnożenia $H dot H$.],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: (center, right, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [$k$], [$N$], [Czas $H dot H$ [s]], [Czas gęsty [s]], [Dane $H^2$ [KB]], [CR($H^2$)], [$||A^2 - H^2||_F^2$],
    [2], [64], [$0.0072$], [$1.8 dot 10^(-5)$], [$55.1$], [$0.58 times$], [$1.0 dot 10^(-25)$],
    [3], [512], [$0.195$], [$0.0016$], [$975.4$], [$2.10 times$], [$1.5 dot 10^(-24)$],
    [4], [4096], [$4.45$], [$1.15$], [$10 thin 781$], [$12.16 times$], [$1.5 dot 10^(-23)$],
    [], [], [$beta = 1.55$], [$beta = 2.66$], [], [], [],
  )
)

#wykres(
"imgs/mult_time.png",
[Czas mnożenia macierzy przez samą siebie w funkcji rozmiaru $N = 2^(3k)$ wraz z dopasowaniem $alpha N^beta$.],
)

*Poprawność.* Błąd względny $||A^2 - H^2||_F slash ||A^2||_F$ wynosi dla wszystkich $k$ około $2.6 dot 10^(-15)$, czyli jest rzędu błędu zaokrągleń. Oznacza to, że ponowna kompresja sum (z $r_max = 8$) nie traciła istotnych informacji: sumy iloczynów liści miały rząd numeryczny nie większy niż $r_max$.

*Złożoność eksperymentalna.* Dla mnożenia H-macierzy $t approx 1.2 dot 10^(-5) thin N^(1.55)$ s, a dla gęstego $t approx 2.1 dot 10^(-10) thin N^(2.66)$ s. Dla mnożenia gęstego wykładnik teoretyczny wynosi $3$; zmierzone $2.7$ jest mniejsze, ponieważ dla małych macierzy dominuje stały narzut, a mnożenie macierzy gęstych w `faer` jest silnie zoptymalizowane (mikrojądra, zachowanie pamięci podręcznej). Wykładnik $1.55$ dla $H dot H$ jest wyraźnie mniejszy niż dla mnożenia gęstego. Po ekstrapolacji obu dopasowań mnożenie na drzewach wyprzedziłoby mnożenie gęste dopiero dla $N$ rzędu $2 dot 10^4$ ($k approx 5$), czego nie sprawdzano. W zakresie badanych rozmiarów jest ono *wolniejsze*: dla $k = 4$ wymaga $4.45$ s wobec $1.15$ s. Powodem jest duży stały koszt: każda suma i każdy iloczyn liści wymagają rozkładu QR i SVD małych macierzy oraz alokacji, a zrównoleglone mnożenie gęste operuje na jednym, dobrze ułożonym w pamięci bloku. Dopasowanie opiera się tylko na trzech punktach, więc podobnie jak wcześniej daje jedynie przybliżoną ocenę wykładnika.

== Weryfikacja w NumPy i GNU Octave

Rust zapisuje do plików macierz $A$, wektor $x$, wynik $H x$ oraz zdekompresowaną macierz $H^2$ (`results/verify`). NumPy (`scripts/verify_numpy.py`) i GNU Octave (`scripts/verify_octave.m`, macierze rzadkie) liczą niezależnie $A x$ oraz $A dot A$ i porównują je z wynikami Rusta.

#figure(
  caption: [Porównanie z NumPy i GNU Octave: $sum_i (A x - H x)_i^2$ oraz $||A^2 - H^2||_F^2$.],
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (center, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [$k$], [$N$], [$sum (A x - H x)^2$ NumPy], [$sum (A x - H x)^2$ Octave], [$||A^2 - H^2||_F^2$ NumPy], [$||A^2 - H^2||_F^2$ Octave],
    [2], [64], [$2.3 dot 10^(-28)$], [$2.4 dot 10^(-28)$], [$1.0 dot 10^(-25)$], [$1.0 dot 10^(-25)$],
    [3], [512], [$2.0 dot 10^(-27)$], [$2.1 dot 10^(-27)$], [$1.5 dot 10^(-24)$], [$1.5 dot 10^(-24)$],
    [4], [4096], [$1.6 dot 10^(-26)$], [$1.6 dot 10^(-26)$], [$1.5 dot 10^(-23)$], [$1.5 dot 10^(-23)$],
  )
)

Niezależne środowiska dają ten sam wynik co Rust, co potwierdza poprawność mnożenia przez wektor oraz mnożenia macierzy skompresowanych. Błędy względne $||A^2 - H^2||_F slash ||A^2||_F$ w NumPy i Octave wynoszą $2.6 dot 10^(-15)$.

= Wnioski końcowe

- *Struktura macierzy.* Macierz topologii siatki 3D jest rzadka (od $24%$ do $0.58%$ niezerowych elementów). Największy zysk z kompresji dają bloki zerowe poza pasmem; bloki w paśmie mają losowe wartości, więc niski rząd występuje tylko w małych blokach i w narożnikach pasma.
- *Kompresja.* Dla $k = 4$ H-macierz zajmuje $7.0$ MB zamiast $128$ MB ($"CR" = 18.7$). Dla $k = 2$ nie ma zysku ($"CR" = 0.97$), bo macierz jest prawie gęsta. Koszt budowy drzewa jest duży ($34.7$ s dla $k = 4$, wykładnik $approx 2.2$), ponieważ w każdym węźle liczymy pełne SVD.
- *Mnożenie przez wektor.* Wykonuje się bez dekompresji i daje wynik zgodny z mnożeniem macierzy gęstej do błędu zaokrągleń. Dla $k = 4$ jest $39$ razy szybsze niż gęste. Złożoność eksperymentalna: $N^(1.36)$ wobec $N^(2.51)$ dla macierzy gęstej.
- *Mnożenie przez siebie.* Wynik $H^2$ zgadza się z $A^2$ z błędem względnym $2.6 dot 10^(-15)$ (Rust, NumPy i Octave). Wykładnik eksperymentalny ($1.55$) jest wyraźnie mniejszy niż dla mnożenia gęstego ($2.66$), ale w badanym zakresie rozmiarów mnożenie na drzewach jest $4$ razy wolniejsze niż gęste mnożenie z `faer`, ponieważ stały koszt operacji na małych liściach jest duży.
- *Uwaga o bibliotece.* `thin_svd` w `faer 0.19` zwraca dla części bloków z zerowymi wierszami niespójne wektory osobliwe. Rozwiązaniem było sprawdzanie rozkładu i liczenie go dla transpozycji (około $0.04%$ rozkładów).
- *Ograniczenia.* Złożoność eksperymentalna wyznaczona jest z trzech punktów, więc wykładniki są orientacyjne. Wyniki dotyczą jednej realizacji losowej macierzy i jednej platformy.
