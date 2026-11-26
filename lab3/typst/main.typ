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
  #text(size: 19pt, weight: "bold")[Sprawozdanie – Ćwiczenie 3]
  #v(0.3em)
  #text(size: 14pt)[Hierarchiczna kompresja macierzy (H-macierze) z wykorzystaniem częściowego rozkładu SVD (rSVD)]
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
    *Data:* #datetime(year: 2026, month: 11, day: 11).display("[day].[month].[year]")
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

Celem trzeciego ćwiczenia laboratoryjnego jest zaprojektowanie, implementacja, optymalizacja oraz dogłębna analiza numeryczna rekurencyjnej kompresji macierzy opartej na teorii *macierzy hierarchicznych (H-macierzy)* oraz *częściowej dekompozycji według wartości osobliwych (rSVD – truncated Singular Value Decomposition)*.

W ramach ćwiczenia zrealizowano następujące zadania inżynierskie i badawcze:
1. *Przetwarzanie obrazu w przestrzeni barw RGB:* Wykorzystanie bogatej w szczegóły kolorowej bitmapy o wymiarach $N times N = 512 times 512$ pikseli ($2^9 times 2^9$) oraz rozbicie jej na trzy niezależne macierze kanałów $R, G, B in [0, 255]^(512 times 512)$.
2. *Rekurencyjna dekompozycja drzewiasta (CreateTree oraz CompressMatrix):* Implementacja algorytmów budowy drzewa czwórkowego (*quadtree*) macierzy hierarchicznej z dynamicznym testem dopuszczalności (*admissibility condition*) opartym na progu błędu $delta$ oraz zadanym maksymalnym rzędzie podbloku $r$.
3. *Implementacja rysowacza struktury H-macierzy:* Moduł generujący wizualizację podziału blokowego z zaznaczeniem ramki każdego podbloku oraz pasów poziomych i pionowych o grubości $r$ (tworzących charakterystyczny kształt litery „$Gamma$”), reprezentujących macierze czynnikowe $U$ i $V$.
4. *Implementacja rysowacza skompresowanej bitmapy:* Rekurencyjna dekompresja drzewa liści niskorządowych i zerowych, rekonstrukcja poszczególnych kanałów $R, G, B$ oraz złożenie wyjściowej skompresowanej fotografii RGB.
5. *Badanie 6 obowiązkowych oraz 2 optymalnych wariantów kompresji:* Wyznaczenie pełnego widma wartości osobliwych $sigma_1, dots, sigma_(512)$ każdego kanału i przebadanie konfiguracji dla $r in {1, 4}$ oraz progów $delta in {sigma_1, sigma_(512), sigma_(256)}$, a także dobór parametrów maksymalizujących kompresję przy zachowaniu wysokiej wierności wizualnej ($"PSNR" approx 32$ dB).
6. *Pomiary pamięci, liczby operacji (FLOPs) oraz czasu wykonania:* Zliczenie dokładnej liczby operacji zmiennoprzecinkowych oraz pomiary czasu kompresji i dekompresji.
7. *Weryfikacja numeryczna z NumPy oraz GNU Octave:* Porównanie wartości osobliwych wyznaczonych przez `faer` z referencyjnymi środowiskami algebry liniowej (LAPACK).
8. *Wariant w przestrzeni HSV:* Powtórzenie kompresji dla kanałów H, S, V (widmo, 6 zadanych kombinacji parametrów, dobór parametrów optymalnych) i porównanie z wariantem RGB.

== Język implementacji oraz parametry sprzętowe

Zgodnie z wymaganiami zadania obliczenia wykonano w języku kompilowanym. Do implementacji wybrano język *Rust* (kompilator `rustc 1.99.1`), a operacje algebry liniowej, w tym rozkład SVD, zrealizowano z użyciem biblioteki `faer 0.19`.

*Parametry platformy testowej:*
- *Procesor:* 12th Gen Intel(R) Core(TM) i5-1235U (architektura Alder Lake, 2 rdzenie Golden Cove Performance + 8 rdzeni Gracemont Efficient, 12 wątków, maksymalne taktowanie Turbo $4.40$ GHz).
- *Pamięć podręczna:* L1d: $352$ KiB, L2: $6.5$ MiB, L3: $12$ MiB (współdzielona).
- *Pamięć operacyjna:* $16$ GB DDR4.
- *System operacyjny:* EndeavourOS Linux (kernel 7.2.9-arch1-1 x86_64).

= Opis teoretyczny i pseudokod algorytmów

== Podstawy matematyczne dekompozycji SVD i aproksymacji niskorządowej (rSVD)

Dla dowolnej rzeczywistej macierzy prostokątnej $M in RR^(m times n)$ (gdzie bez straty ogólności zakładamy $m >= n$) istnieje rozkład według wartości osobliwych (*Singular Value Decomposition – SVD*):
$ M = U D V^T = sum_(i=1)^n sigma_i u_i v_i^T $
gdzie:
- $U in RR^(m times m)$ jest macierzą ortogonalną ($U^T U = I_m$), której kolumny $u_i$ stanowią lewostronne wektory osobliwe,
- $V in RR^(n times n)$ jest macierzą ortogonalną ($V^T V = I_n$), której kolumny $v_i$ stanowią prawostronne wektory osobliwe,
- $D in RR^(m times n)$ jest macierzą pseudodiagonalną zawierającą nieujemne wartości osobliwe uporządkowane nierosnąco:
  $ sigma_1 >= sigma_2 >= dots >= sigma_n >= 0 $

=== Twierdzenie Eckarta-Younga-Mirsky'ego (Najlepsza aproksymacja niskorządowa)

*Twierdzenie:* Niech $M = U D V^T$ będzie rozkładem SVD macierzy $M in RR^(m times n)$. Wówczas dla dowolnego rzędu $r < n$, macierz zredukowana:
$ tilde(M)_r = sum_(i=1)^r sigma_i u_i v_i^T = U_r D_r V_r^T $
stanowi najlepszą aproksymację macierzy $M$ wśród wszystkich macierzy o rzędzie co najwyżej $r$ w normie spektralnej oraz normie Frobeniusa:
$ min_(op("rank")(X) <= r) ||M - X||_2 = ||M - tilde(M)_r||_2 = sigma_(r+1) $
$ min_(op("rank")(X) <= r) ||M - X||_F = ||M - tilde(M)_r||_F = sqrt(sum_(i=r+1)^n sigma_i^2) $

Powyższa własność leży u podstaw kompresji macierzowej: odrzucenie wyrazów od $r+1$ do $n$ wprowadza błąd w normie spektralnej dokładnie równy $(r+1)$-szej wartości osobliwej $sigma_(r+1)$. Jeżeli $sigma_(r+1) < delta$, to błąd odcięcia jest ściśle kontrolowany przez zadany próg tolerancji $delta$.

=== Opłacalność pamięciowa reprezentacji niskorządowej

Macierz gęsta o wymiarach $m times n$ wymaga zapamiętania $m dot n$ liczb zmiennoprzecinkowych. Zapis macierzy w postaci iloczynu czynników niskorządowych $tilde(M)_r = U_r V_r$, gdzie $U_r in RR^(m times r)$ oraz $V_r = D_r V_r^T in RR^(r times n)$, wymaga przechowania:
$ N_("comp") = m dot r + r dot n = r (m + n) $
liczb. Kompresja podbloku kwadratowego $n times n$ do liścia rzędu $r$ przynosi oszczędność pamięci wtedy i tylko wtedy, gdy:
$ 2 r n < n^2 <=> r < n / 2 $
Dla bloku $512 times 512$ i rzędu $r = 4$, zamiast $262 thin 144$ liczb przechowujemy zaledwie $4 dot (512 + 512) = 4 thin 096$ liczb, co oznacza ponad *64-krotną redukcję objętości danych*!

== Idea macierzy hierarchicznych (H-macierzy)

Pojedyncza globalna aproksymacja SVD całej macierzy obrazu może prowadzić do rozmycia drobnych krawędzi i utraty detali o wysokich częstotliwościach przestrzennych. Rozwiązaniem tego problemu jest *reprezentacja hierarchiczna (drzewo czwórkowe – quadtree)*:
1. Jeżeli dany blok macierzy jest gładki (jego $(r+1)$-sza wartość osobliwa spełnia $sigma_(r+1) < delta$), kompresujemy go bezpośrednio do liścia niskorządowego rzędu $r$.
2. Jeżeli blok zawiera ostre krawędzie lub skomplikowaną teksturę ($sigma_(r+1) >= delta$), dzielimy go geometrycznie na 4 mniejsze ćwiartki: górno-lewą ($A_(11)$), górno-prawą ($A_(12)$), dolno-lewą ($A_(21)$) i dolno-prawą ($A_(22)$).
3. Procedurę powtarzamy rekurencyjnie aż do spełnienia kryterium dopuszczalności lub osiągnięcia minimalnego rozmiaru bloku ($2 times 2$).

#algo-box([Rekurencyjna budowa drzewa macierzy hierarchicznej (`CreateTree`)])[
  *Wejście:* macierz $A in RR^(N times N)$, zakresy indeksów wierszy $[t_("min"), t_("max"))$ oraz kolumn $[s_("min"), s_("max"))$, maksymalny dopuszczalny rząd liścia $r in NN_+$, próg tolerancji wartości osobliwych $delta > 0$ \
  *Wyjście:* korzeń poddrzewa $v$ reprezentujący skompresowany blok $A(t_("min"):t_("max"), s_("min"):s_("max"))$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"CreateTree"(A, t_("min"), t_("max"), s_("min"), s_("max"), r, delta)$: \
  #ind(1) *1.* Wyznacz wymiary bieżącego podbloku: $m <- t_("max") - t_("min")$ oraz $n <- s_("max") - s_("min")$. \
  #ind(1) *2.* *Jeżeli* podblok jest zerowy ($max_(i, j) |A(t_("min") + i, s_("min") + j)| < 10^(-12)$), *wówczas:* \
  #ind(2) Utwórz liść zerowy $v$: $v."rank" <- 0$, $v."sons" <- emptyset$, $v."size" <- (m, n)$ i *zwróć* $v$. \
  #ind(1) *3.* Wyznacz zredukowany rozkład SVD podbloku: \
  #ind(2) $(U, D, V) <- "truncatedSVD"(A(t_("min"):t_("max"), s_("min"):s_("max")), r + 1)$, gdzie $D = "diag"(sigma_1, sigma_2, dots)$. \
  #ind(1) *4.* Sprawdź warunek dopuszczalności (*admissibility condition*): \
  #ind(2) *Jeżeli* $min(m, n) <= r$ *lub* $sigma_(r+1) < delta$ *lub* $min(m, n) <= 2$, *wówczas:* \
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
  #ind(1) *2.* *Jeżeli* największa wartość osobliwa $sigma_1 < delta$, *wówczas:* \
  #ind(2) Utwórz liść zerowy $v$: $v."rank" <- 0$, $v."sons" <- emptyset$, $v."size" <- (m, n)$ i *zwróć* $v$. \
  #ind(1) *3.* Wyznacz efektywny rząd aproksymacji: $k <- min(r, min(m, n))$. \
  #ind(1) *4.* Utwórz nowy liść niskorządowy $v$ i zapisz pierwszych $k$ składowych rozkładu rSVD: \
  #ind(2) $v."rank" <- k, quad v."singular_values" <- (sigma_1, dots, sigma_k)$ \
  #ind(2) $v.U <- U(:, 1:k) in RR^(m times k)$ \
  #ind(2) $v.V <- "diag"(sigma_1, dots, sigma_k) dot V(:, 1:k)^T in RR^(k times n)$ \
  #ind(2) $v."sons" <- emptyset, quad v."size" <- (m, n)$ \
  #ind(1) *5.* *Zwróć* liść $v$.
]

#v(0.5em)

#algo-box([Rekurencyjna dekompresja H-macierzy (`DecompressMatrix`)])[
  *Wejście:* korzeń drzewa H-macierzy $v$ \
  *Wyjście:* zrekonstruowana macierz gęsta $tilde(A) in RR^(m times n)$ \
  #line(length: 100%, stroke: 0.4pt + luma(200))
  *Procedura* $"DecompressMatrix"(v)$: \
  #ind(1) *1.* *Jeżeli* $v."sons" = emptyset$ oraz $v."rank" = 0$ (liść zerowy), *wówczas zwróć* macierz zerową $bold(0)_(m times n)$. \
  #ind(1) *2.* *Jeżeli* $v."sons" = emptyset$ oraz $v."rank" = k > 0$ (liść niskorządowy), *wówczas zwróć* iloczyn $v.U dot v.V in RR^(m times n)$. \
  #ind(1) *3.* *Jeżeli* $v."sons" = (v_(11), v_(12), v_(21), v_(22))$ (węzeł wewnętrzny), *wówczas zwróć* macierz złożoną z 4 bloków: \
  #ind(2) $tilde(A) <- mat(delim: "(",
    "DecompressMatrix"(v_(11)), "DecompressMatrix"(v_(12));
    "DecompressMatrix"(v_(21)), "DecompressMatrix"(v_(22))
  )$
]


= Najważniejsze fragmenty kodu źródłowego (Rust)

== Definicja węzła drzewa H-macierzy (`HNode` oraz `HNodeKind`)

Poniższy listing przedstawia definicję rekurencyjnego drzewa czwórkowego w języku Rust. Wykorzystano typ wyliczeniowy `enum` oraz inteligentny wskaźnik `Box<[HNode; 4]>` o zerowym narzucie pamięciowym:

```rust
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum HNodeKind {
    Zero,
    Leaf {
        rank: usize,
        singular_values: Vec<f64>,
        u: Vec<f64>,
        v: Vec<f64>,
    },
    Internal {
        children: Box<[HNode; 4]>,
    },
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HNode {
    pub t_min: usize,
    pub t_max: usize,
    pub s_min: usize,
    pub s_max: usize,
    pub kind: HNodeKind,
}
```

== Rekurencyjna funkcja kompresji `create_tree`

Procedura pobiera wycinek macierzy, wykonuje cienki rozkład SVD za pomocą biblioteki `faer`, sprawdza warunek dopuszczalności i podejmuje decyzję o kompresji do liścia lub podziale na 4 podbloki:

```rust
pub fn create_tree(
    a: &Mat<f64>,
    t_min: usize, t_max: usize, s_min: usize, s_max: usize,
    r: usize, delta: f64, flops: &mut u64,
) -> HNode {
    let m = t_max - t_min;
    let n = s_max - s_min;

    let mut max_val: f64 = 0.0;
    for i in t_min..t_max {
        for j in s_min..s_max {
            let v = a.read(i, j).abs();
            if v > max_val { max_val = v; }
        }
    }
    if max_val < 1e-12 {
        return HNode { t_min, t_max, s_min, s_max, kind: HNodeKind::Zero };
    }

    let block = Mat::from_fn(m, n, |i, j| a.read(t_min + i, s_min + j));
    let svd = block.thin_svd();
    let s_diag = svd.s_diagonal();
    let min_mn = m.min(n);

    let (d_max, d_min) = if m >= n { (m as u64, n as u64) } else { (n as u64, m as u64) };
    *flops += 4 * d_max * d_max * d_min + 8 * d_max * d_min * d_min + 9 * d_min.pow(3);

    let is_admissible = if min_mn <= r {
        true
    } else {
        s_diag.read(r) < delta
    };

    if is_admissible || m <= 2 || n <= 2 {
        compress_matrix(t_min, t_max, s_min, s_max, &svd, r, delta, flops)
    } else {
        let t_mid = t_min + m / 2;
        let s_mid = s_min + n / 2;
        let tl = create_tree(a, t_min, t_mid, s_min, s_mid, r, delta, flops);
        let tr = create_tree(a, t_min, t_mid, s_mid, s_max, r, delta, flops);
        let bl = create_tree(a, t_mid, t_max, s_min, s_mid, r, delta, flops);
        let br = create_tree(a, t_mid, t_max, s_mid, s_max, r, delta, flops);
        HNode {
            t_min, t_max, s_min, s_max,
            kind: HNodeKind::Internal { children: Box::new([tl, tr, bl, br]) },
        }
    }
}
```

== Dekompresja H-macierzy do postaci gęstej (`decompress_hmatrix`)

Procedura rekurencyjnie odtwarza pełną macierz $tilde(A)$ z drzewa: bloki zerowe są wypełniane zerami, w liściach wyznaczany jest iloczyn $U dot V$ (koszt $m n (2k - 1)$ FLOPs na liść), a węzły wewnętrzne przekazują wywołanie do czterech potomków. Funkcja służy do obliczania błędu rekonstrukcji $||A - tilde(A)||_F$ oraz do wizualizacji wyników:

```rust
pub fn decompress_hmatrix(node: &HNode, out: &mut Mat<f64>, flops: &mut u64) {
    match &node.kind {
        HNodeKind::Zero => {
            for i in node.t_min..node.t_max {
                for j in node.s_min..node.s_max {
                    out.write(i, j, 0.0);
                }
            }
        }
        HNodeKind::Leaf { rank, u, v, .. } => {
            let (m, n, k) = (node.nrows(), node.ncols(), *rank);
            for i in 0..m {
                for j in 0..n {
                    let mut sum = 0.0;
                    for p in 0..k {
                        sum += u[i * k + p] * v[p * n + j];
                    }
                    out.write(node.t_min + i, node.s_min + j, sum);
                }
            }
            if k > 0 {
                *flops += (m * n * (2 * k - 1)) as u64;
            }
        }
        HNodeKind::Internal { children } => {
            for child in children.iter() {
                decompress_hmatrix(child, out, flops);
            }
        }
    }
}
```


== Konwersja RGB – HSV (`rgb_to_hsv_pixel`, `hsv_to_rgb_pixel`)

Funkcje przeliczają pojedynczy piksel. Wszystkie kanały mają zakres $[0, 255]$ (`HSV_RANGE = 255.0`). Konwersja odwrotna przyjmuje także wartości przybliżone po dekompresji: barwę zawija modulo, a nasycenie i jasność przycina do zakresu:

```rust
pub fn rgb_to_hsv_pixel(r: f64, g: f64, b: f64) -> (f64, f64, f64) {
    let max = r.max(g).max(b);
    let chroma = max - r.min(g).min(b);

    let sector = if chroma == 0.0 {
        0.0
    } else if max == r {
        ((g - b) / chroma).rem_euclid(6.0)
    } else if max == g {
        (b - r) / chroma + 2.0
    } else {
        (r - g) / chroma + 4.0
    };
    let saturation = if max == 0.0 { 0.0 } else { chroma / max };

    (sector / 6.0 * HSV_RANGE, saturation * HSV_RANGE, max)
}

pub fn hsv_to_rgb_pixel(h: f64, s: f64, v: f64) -> (f64, f64, f64) {
    let sector = wrap_hue(h) / HSV_RANGE * 6.0;
    let saturation = s.clamp(0.0, HSV_RANGE) / HSV_RANGE;
    let value = v.clamp(0.0, HSV_RANGE);

    let chroma = value * saturation;
    let x = chroma * (1.0 - (sector.rem_euclid(2.0) - 1.0).abs());
    let m = value - chroma;

    let (r, g, b) = match sector as u32 {
        0 => (chroma, x, 0.0),
        1 => (x, chroma, 0.0),
        2 => (0.0, chroma, x),
        3 => (0.0, x, chroma),
        4 => (x, 0.0, chroma),
        _ => (chroma, 0.0, x),
    };
    (r + m, g + m, b + m)
}

pub fn wrap_hue(h: f64) -> f64 {
    h.rem_euclid(HSV_RANGE)
}
```

= Weryfikacja numeryczna rozkładu SVD (Rust `faer` vs NumPy vs GNU Octave)

Kompresja hierarchiczna opiera się na rozkładzie SVD każdego bloku: z wartości osobliwych $sigma_i$ wyznaczany jest warunek dopuszczalności $sigma_(r+1) < delta$, a z czynników $U$, $Sigma$, $V$ budowane są liście niskorządowe. Dlatego poprawność całego algorytmu wymaga najpierw potwierdzenia, że rozkład SVD z biblioteki `faer` jest zgodny z implementacjami referencyjnymi: pakietem NumPy (`np.linalg.svd`, NumPy 2.5.4) oraz GNU Octave (`svd`, wersja 11.3.0). Oba środowiska korzystają z biblioteki LAPACK.

Porównano wektory wartości osobliwych $sigma^("Rust")$ z $sigma^("NumPy")$ oraz $sigma^("Octave")$ dla tych samych macierzy: macierzy testowej $4 times 4$ o rzędzie 2, wycinka $16 times 16$ kanału Red oraz pełnych kanałów R, G, B bitmapy ($512 times 512$). Błąd względny odniesiono do największej wartości osobliwej $sigma_1$.

#figure(
  caption: [Zgodność wartości osobliwych: Rust (`faer`) vs NumPy oraz GNU Octave.],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: (left, center, right, right, right, right, center),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    table.header(
      [Macierz testowa], [Wymiar],
      [$max_i |sigma_i^("Rust") - sigma_i^("NumPy")|$], [Błąd wzgl. NumPy $slash sigma_1$],
      [$max_i |sigma_i^("Rust") - sigma_i^("Octave")|$], [Błąd wzgl. Octave $slash sigma_1$],
      [Zgodność maszynowa],
    ),
    [Macierz testowa], [$4 times 4$], [$2.78 times 10^(-15)$], [$1.63 times 10^(-16)$], [$3.55 times 10^(-15)$], [$2.08 times 10^(-16)$], [TAK],
    [Wycinek kanału Red], [$16 times 16$], [$1.71 times 10^(-13)$], [$3.80 times 10^(-16)$], [$3.41 times 10^(-13)$], [$7.60 times 10^(-16)$], [TAK],
    [Kanał Red (pełny)], [$512 times 512$], [$2.18 times 10^(-11)$], [$3.55 times 10^(-16)$], [$1.46 times 10^(-11)$], [$2.37 times 10^(-16)$], [TAK],
    [Kanał Green (pełny)], [$512 times 512$], [$2.18 times 10^(-11)$], [$4.69 times 10^(-16)$], [$8.73 times 10^(-11)$], [$1.88 times 10^(-15)$], [TAK],
    [Kanał Blue (pełny)], [$512 times 512$], [$2.18 times 10^(-11)$], [$4.25 times 10^(-16)$], [$1.46 times 10^(-11)$], [$2.83 times 10^(-16)$], [TAK],
  )
)

Błąd bezwzględny rośnie wraz z wartością $sigma_1$ (od $17$ dla macierzy $4 times 4$ do ok. $6 dot 10^4$ dla kanału Red), natomiast błąd względny nie przekracza $2 times 10^(-15)$ (dla NumPy ok. $10^(-16)$, dla Octave od $2 times 10^(-16)$ do $2 times 10^(-15)$), czyli jest rzędu kilku jednostek precyzji maszynowej `f64` ($epsilon approx 2.2 times 10^(-16)$, IEEE 754). Rozkład SVD z `faer` jest więc numerycznie równoważny rozkładom z NumPy i GNU Octave. Porównanie z Octave odtwarza skrypt `scripts/verify_octave.m`, a z NumPy notebook `lab3.ipynb`.

= Wyniki eksperymentalne i wizualizacja kompresji bitmapy RGB

== Bitmapa oryginalna oraz widmo wartości osobliwych kanałów R, G, B

Do eksperymentu wykorzystano kolorową fotografię krajobrazu o wymiarach $512 times 512$ pikseli, charakteryzującą się bogatą paletą barw (zachód słońca nad jeziorem, góry, sylwetki architektury oraz odbicia w falującej wodzie).

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.8em,
figure(image("imgs/orig_rgb.png", width: 100%), caption: [Oryginał RGB]),
figure(image("imgs/orig_r.png", width: 100%), caption: [Kanał Red]),
figure(image("imgs/orig_g.png", width: 100%), caption: [Kanał Green]),
figure(image("imgs/orig_b.png", width: 100%), caption: [Kanał Blue]),
)

#v(0.6em)

Wartości charakterystyczne widma wyznaczone z pełnego rozkładu SVD każdego kanału:

#figure(
caption: [Charakterystyczne wartości osobliwe kanałów RGB ($512 times 512$).],
table(
columns: (auto, auto, auto, auto, auto),
align: (left, right, right, right, right),
stroke: 0.5pt + luma(180),
inset: 6pt,
[Kanał barwny], [$sigma_1$ (maksymalna)], [$sigma_(256) = sigma_(2^k slash 2)$ (środkowa)], [$sigma_(512) = sigma_(2^k)$ (najmniejsza)], [Wskaźnik uwarunkowania $op("cond")(A)$],
[Kanał Red (R)], [$61 thin 407.88$], [$79.51$], [$0.008$], [$7.68 times 10^6$],
[Kanał Green (G)], [$46 thin 496.82$], [$56.66$], [$0.046$], [$1.01 times 10^6$],
[Kanał Blue (B)], [$51 thin 335.69$], [$43.78$], [$0.109$], [$4.71 times 10^5$],
)
)

#wykres(
"imgs/singular_values_rgb.png",
[Widmo wartości osobliwych $sigma_1, dots, sigma_(512)$ kanałów RGB w skali logarytmicznej (po lewej) oraz skumulowana energia widma $sum_(i=1)^k sigma_i^2 / ||A||_F^2$ (po prawej). Już pierwsze 30 wartości osobliwych skupia ponad 99% energii sygnału wizualnego.],
)

== Wizualizacja kompresji dla 6 zadanych kombinacji parametrów $(r, delta)$

Zgodnie z instrukcją ćwiczenia przebadano 6 obowiązkowych kombinacji parametrów:

- $r = 1, quad delta = sigma_1$
- $r = 1, quad delta = sigma_(512)$
- $r = 1, quad delta = sigma_(256)$
- $r = 4, quad delta = sigma_1$
- $r = 4, quad delta = sigma_(512)$
- $r = 4, quad delta = sigma_(256)$

Dla każdego przypadku poniżej przedstawiono:

- 3 rysunki struktury skompresowanej macierzy (dla kanałów R, G, B),
- 3 zrekonstruowane kanały barwne,
- połączony wynikowy obraz RGB.

=== Przypadek 1: $r = 1$ oraz $delta = sigma_1$

Próg $delta = sigma_1$ jest równy największej wartości osobliwej w macierzy. W związku z tym warunek dopuszczalności $sigma_2 < delta$ jest spełniony natychmiast w korzeniu drzewa (poziom 0). Algorytm nie dokonuje żadnego podziału – cała macierz $512 times 512$ reprezentowana jest przez pojedynczy liść rzędu 1.

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case1_tree_r.png", width: 100%), caption: [Drzewo R]),
figure(image("imgs/case1_tree_g.png", width: 100%), caption: [Drzewo G]),
figure(image("imgs/case1_tree_b.png", width: 100%), caption: [Drzewo B]),
figure(image("imgs/case1_rec_rgb.png", width: 100%), caption: [Rekonstrukcja RGB]),
)

#grid(
columns: (1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case1_rec_r.png", width: 100%), caption: [Kanał R ($"CR"=255.8 times$)]),
figure(image("imgs/case1_rec_g.png", width: 100%), caption: [Kanał G ($"CR"=255.8 times$)]),
figure(image("imgs/case1_rec_b.png", width: 100%), caption: [Kanał B ($"CR"=255.8 times$)]),
)

*Wnioski analityczne:* Stopień kompresji jest ekstremalnie wysoki ($"CR" = 255.75 times$, oszczędność pamięci $99.6%$), jednak jakość obrazu jest niska ($"PSNR" = 17.25$ dB). Widoczne są jedynie dominujące globalne gradienty jasności.

=== Przypadek 2: $r = 1$ oraz $delta = sigma_(512)$

Próg $delta = sigma_(512)$ odpowiada najmniejszej wartości osobliwej (bliskiej zeru: $0.008 - 0.109$). Niemal żaden blok na wyższych poziomach nie spełnia kryterium $sigma_2 < delta$. Drzewo dzieli się intensywnie aż do osiągnięcia najniższego poziomu ($2 times 2$).

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case2_tree_r.png", width: 100%), caption: [Drzewo R]),
figure(image("imgs/case2_tree_g.png", width: 100%), caption: [Drzewo G]),
figure(image("imgs/case2_tree_b.png", width: 100%), caption: [Drzewo B]),
figure(image("imgs/case2_rec_rgb.png", width: 100%), caption: [Rekonstrukcja RGB]),
)

#grid(
columns: (1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case2_rec_r.png", width: 100%), caption: [Kanał R]),
figure(image("imgs/case2_rec_g.png", width: 100%), caption: [Kanał G]),
figure(image("imgs/case2_rec_b.png", width: 100%), caption: [Kanał B]),
)

*Wnioski analityczne:* Jakość wizualna jest wysoka ($"PSNR" = 39.22$ dB), jednak z powodu głębokiego podziału na olbrzymią liczbę mikroliści trzeba zapisać więcej liczb niż w oryginale ($"CR" = 0.81 times$, ujemna oszczędność pamięci $-23.7%$). Liść $2 times 2$ rzędu $1$ wymaga $5$ liczb zamiast $4$.

=== Przypadek 3: $r = 1$ oraz $delta = sigma_(256)$

Próg $delta = sigma_(256)$ leży w połowie widma wartości osobliwych ($43.78 - 79.51$). Zapewnia on zbalansowany podział hierarchiczny: obszary gładkie (niebo, tafla wody) kompresują się na poziomie bloków $64 times 64$ i $32 times 32$, a obszary krawędzi dzielą się głębiej.

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case3_tree_r.png", width: 100%), caption: [Drzewo R]),
figure(image("imgs/case3_tree_g.png", width: 100%), caption: [Drzewo G]),
figure(image("imgs/case3_tree_b.png", width: 100%), caption: [Drzewo B]),
figure(image("imgs/case3_rec_rgb.png", width: 100%), caption: [Rekonstrukcja RGB]),
)

#grid(
columns: (1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case3_rec_r.png", width: 100%), caption: [Kanał R ($"CR"=3.49 times$)]),
figure(image("imgs/case3_rec_g.png", width: 100%), caption: [Kanał G ($"CR"=3.49 times$)]),
figure(image("imgs/case3_rec_b.png", width: 100%), caption: [Kanał B ($"CR"=3.49 times$)]),
)

*Wnioski analityczne:* Bardzo udana konfiguracja kompresji: stopień kompresji wynosi 3.49x (oszczędność pamięci 71.3%), przy zachowaniu znakomitej jakości obrazu ($"PSNR" = 35.40$ dB).

=== Przypadek 4: $r = 4$ oraz $delta = sigma_1$

Podobnie jak w Przypadku 1, wysoki próg $delta = sigma_1$ powoduje natychmiastową kompresję w korzeniu drzewa, lecz zachowane zostają 4 składowe osobliwe ($r=4$).

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case4_tree_r.png", width: 100%), caption: [Drzewo R]),
figure(image("imgs/case4_tree_g.png", width: 100%), caption: [Drzewo G]),
figure(image("imgs/case4_tree_b.png", width: 100%), caption: [Drzewo B]),
figure(image("imgs/case4_rec_rgb.png", width: 100%), caption: [Rekonstrukcja RGB]),
)

#grid(
columns: (1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case4_rec_r.png", width: 100%), caption: [Kanał R ($"CR"=63.9 times$)]),
figure(image("imgs/case4_rec_g.png", width: 100%), caption: [Kanał G ($"CR"=63.9 times$)]),
figure(image("imgs/case4_rec_b.png", width: 100%), caption: [Kanał B ($"CR"=63.9 times$)]),
)

*Wnioski analityczne:* Stopień kompresji wynosi 63.94x (oszczędność pamięci $98.4%$). Dzięki czterem składowym bazowym obraz jest znacznie bardziej czytelny niż w Przypadku 1 ($"PSNR" = 20.68$ dB), zarysowują się główne kontury gór i architektury.

=== Przypadek 5: $r = 4$ oraz $delta = sigma_(512)$

Bardzo niski próg przy rzędzie $r=4$. Wszystkie podbloki aż do najmniejszych wymiarów zachowują do 4 wartości osobliwych.

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case5_tree_r.png", width: 100%), caption: [Drzewo R]),
figure(image("imgs/case5_tree_g.png", width: 100%), caption: [Drzewo G]),
figure(image("imgs/case5_tree_b.png", width: 100%), caption: [Drzewo B]),
figure(image("imgs/case5_rec_rgb.png", width: 100%), caption: [Rekonstrukcja RGB]),
)

#grid(
columns: (1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case5_rec_r.png", width: 100%), caption: [Kanał R]),
figure(image("imgs/case5_rec_g.png", width: 100%), caption: [Kanał G]),
figure(image("imgs/case5_rec_b.png", width: 100%), caption: [Kanał B]),
)

*Wnioski analityczne:* Rekonstrukcja jest matematycznie bezstratna ($"PSNR" = 99.00$ dB), jednak rozmiar zapisanych danych jest ponad dwukrotnie większy od oryginału ($"CR" = 0.45 times$). Liść $2 times 2$ rzędu $2$ wymaga $10$ liczb zamiast $4$.

=== Przypadek 6: $r = 4$ oraz $delta = sigma_(256)$

Zastosowanie rzędu $r=4$ przy progu środkowym $sigma_(256)$.

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case6_tree_r.png", width: 100%), caption: [Drzewo R]),
figure(image("imgs/case6_tree_g.png", width: 100%), caption: [Drzewo G]),
figure(image("imgs/case6_tree_b.png", width: 100%), caption: [Drzewo B]),
figure(image("imgs/case6_rec_rgb.png", width: 100%), caption: [Rekonstrukcja RGB]),
)

#grid(
columns: (1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/case6_rec_r.png", width: 100%), caption: [Kanał R ($"CR"=2.30 times$)]),
figure(image("imgs/case6_rec_g.png", width: 100%), caption: [Kanał G ($"CR"=2.30 times$)]),
figure(image("imgs/case6_rec_b.png", width: 100%), caption: [Kanał B ($"CR"=2.30 times$)]),
)

*Wnioski analityczne:* Znakomita jakość wizualna ($"PSNR" = 43.30$ dB, wierność nieodróżnialna gołym okiem) przy ponad dwukrotnej redukcji danych ($"CR" = 2.30 times$, oszczędność $56.5%$).

== Dobór optymalnych parametrów kompresji

Zgodnie z poleceniem w instrukcji („Proszę spróbować jak najlepiej skompresować bitmapę (dobrać parametry) jeśli nie są Państwo zadowoleni z powyższych parametrów”) parametry dobrano przeszukaniem siatki. Sprawdzono $r in {1, 2, 4, 8}$ i progi $delta = m dot sigma_(256)$ dla $m in {0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 20}$, wybierając największy CR przy $"PSNR" >= 32$ dB (skrypt `scripts/hsv_analysis.py`). Opt 1 używa wspólnego mnożnika $m$ dla wszystkich kanałów, a Opt 2 osobnego dla każdego kanału.

=== Konfiguracja Opt 1: wspólny mnożnik, $r = 4$ oraz $delta = 4 sigma_(256)$

- *Stopień kompresji:* 4.39x (oszczędność pamięci 77.2%, redukcja z $6144$ KB do $1398$ KB).
- *Jakość:* $"PSNR" = 32.82$ dB, błąd Frobeniusa $5.29%$.
- *Wniosek:* płynne gradienty, ostre krawędzie budynków i brak widocznych artefaktów blokowych.

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/opt1_tree_r.png", width: 100%), caption: [Opt 1: Drzewo R]),
figure(image("imgs/opt1_tree_g.png", width: 100%), caption: [Opt 1: Drzewo G]),
figure(image("imgs/opt1_tree_b.png", width: 100%), caption: [Opt 1: Drzewo B]),
figure(image("imgs/opt1_rec_rgb.png", width: 100%), caption: [Opt 1: RGB ($"CR"=4.39 times$)]),
)

=== Konfiguracja Opt 2: osobne progi dla kanałów, $r = 2$

Progi: $delta_R = 2 sigma_(256)^R$, $delta_G = 3 sigma_(256)^G$, $delta_B = 6 sigma_(256)^B$.

- *Stopień kompresji:* 4.95x (oszczędność pamięci 79.8%, redukcja z $6144$ KB do $1242$ KB).
- *Jakość:* $"PSNR" = 32.14$ dB, błąd Frobeniusa $5.72%$.
- *Podział progów:* najostrzejszy próg ma kanał R, a najluźniejszy kanał B.
- *Wniosek:* najwyższy CR przy $"PSNR" >= 32$ dB w przeszukanej siatce; jakość pozostaje dobra, choć w odbiciach w wodzie i na krawędziach wzgórz widać lekką kanciastość.

#grid(
columns: (1fr, 1fr, 1fr, 1fr),
gutter: 0.6em,
figure(image("imgs/opt2_tree_r.png", width: 100%), caption: [Opt 2: Drzewo R]),
figure(image("imgs/opt2_tree_g.png", width: 100%), caption: [Opt 2: Drzewo G]),
figure(image("imgs/opt2_tree_b.png", width: 100%), caption: [Opt 2: Drzewo B]),
figure(image("imgs/opt2_rec_rgb.png", width: 100%), caption: [Opt 2: RGB ($"CR"=4.95 times$)]),
)

== Analiza zużycia pamięci oraz liczby operacji (FLOPs)

Rozmiar danych to liczba zapisanych wartości `f64` (macierze $U$, $V$ i wartości osobliwe liści) pomnożona przez $8$ B, przy czym $1$ KB $= 1024$ B. Nie obejmuje struktury drzewa ani pamięci roboczej algorytmu. Z tej samej liczby wartości wynikają CR i oszczędność.

#wykres(

"imgs/memory_usage_comparison.png",
[Porównanie rozmiaru zapisanych danych dla 8 badanych przypadków (po lewej) oraz krzywe kompromisu Rate-Distortion pokazujące jakość PSNR w funkcji stopnia kompresji dla różnych rzędów liścia $r in {1, 2, 4, 8}$ (po prawej).],
)

#wykres(
"imgs/memory_scaling_n.png",
[Skalowanie zapotrzebowania na pamięć w funkcji wymiaru obrazu $n in [32, 1024]$. Wraz ze wzrostem $n$ przewaga H-macierzy nad macierzą gęstą rośnie z $O(n^2)$ do asymptotycznego $O(r n log n)$.],
)

#wykres(
"imgs/time_and_flops_n.png",
[Czas wykonania algorytmów (po lewej) oraz łączna liczba operacji zmiennoprzecinkowych FLOPs (po prawej) w skali logarytmiczno-logarytmicznej w funkcji wymiaru $n$.],
)

=== Zbiorcze zestawienie wyników dla wszystkich 8 konfiguracji

#figure(

caption: [Kompleksowe zestawienie metryk kompresji, pamięci, jakości oraz czasu kompresji dla obrazu $512 times 512$ RGB. Dla Opt 2 brak pomiaru czasu na platformie testowej.],
table(
columns: (auto, auto, auto, auto, auto, auto, auto, auto),
align: (left, center, right, right, right, right, right, right),
stroke: 0.5pt + luma(180),
inset: 5pt,
[Konfiguracja], [r], [Próg $delta$], [CR], [Dane [KB]], [Oszczędność], [PSNR [dB]], [Czas [ms]],
[Case 1], [1], [$sigma_1$], [$255.8 times$], [$24.0$], [$99.6%$], [$17.25$], [$153.7$],
[Case 2], [1], [$sigma_(512)$], [$0.81 times$], [$7 thin 597.9$], [$-23.7%$], [$39.22$], [$1191.0$],
[Case 3], [1], [$sigma_(256)$], [$3.49 times$], [$1 thin 761.6$], [$71.3%$], [$35.40$], [$893.7$],
[Case 4], [4], [$sigma_1$], [$63.9 times$], [$96.1$], [$98.4%$], [$20.68$], [$153.0$],
[Case 5], [4], [$sigma_(512)$], [$0.45 times$], [$13 thin 695.5$], [$-122.9%$], [$99.00$], [$1048.1$],
[Case 6], [4], [$sigma_(256)$], [$2.30 times$], [$2 thin 672.4$], [$56.5%$], [$43.30$], [$777.5$],
[Opt 1], [4], [$4 sigma_(256)$], [$4.39 times$], [$1 thin 398.1$], [$77.2%$], [$32.82$], [$745.9$],
[Opt 2], [2], [osobno dla R, G, B], [$4.95 times$], [$1 thin 242.1$], [$79.8%$], [$32.14$], [—],
)
)

= Wyniki dla kanałów HSV

Cały eksperyment powtórzono dla reprezentacji obrazu w przestrzeni HSV (barwa, nasycenie, jasność). Wyniki RGB z rozdziału 5 stanowią punkt odniesienia. Dla HSV podano tylko metryki niezależne od sprzętu, dlatego tabele nie zawierają czasów.

== Konwersja RGB – HSV i przebieg kompresji

Dla piksela $(R, G, B) in [0, 255]^3$ niech $M = max(R, G, B)$ oraz $C = M - min(R, G, B)$. Wtedy:
$ V = M, quad S = cases(255 dot C / M & "dla" M > 0, 0 & "dla" M = 0), quad H = 255 / 6 dot h $
$ h = cases(0 & "dla" C = 0, ((G - B) / C) mod 6 & "dla" M = R, (B - R) / C + 2 & "dla" M = G, (R - G) / C + 4 & "dla" M = B) $
Przy kilku równych maksimach obowiązuje pierwszy pasujący warunek. Wszystkie trzy kanały mają zakres $[0, 255]$ i są przechowywane jako `f64` bez zaokrąglania, więc sama konwersja w obie strony jest bezstratna (sprawdza to test `tests/test_hsv.rs`).

- Każdy z kanałów H, S, V jest kompresowany niezależnie tym samym algorytmem `CreateTree`. Próg $delta$ wyznaczany jest z wartości osobliwych danego kanału.
- Barwa H jest wielkością *cykliczną*: wartości $0$ i $255$ oznaczają ten sam kolor (czerwień). Po dekompresji H jest zawijane modulo $255$, a S i V są przycinane do $[0, 255]$.
- PSNR i błąd Frobeniusa liczone są *po konwersji rekonstrukcji z powrotem do RGB*, więc można je porównywać bezpośrednio z wynikami z rozdziału 5.

== Kanały H, S, V oraz widmo wartości osobliwych

#grid(
  columns: (1fr, 1fr, 1fr, 1fr),
  gutter: 0.8em,
  figure(image("imgs/orig_rgb.png", width: 100%), caption: [Oryginał RGB]),
  figure(image("imgs/hsv_orig_h.png", width: 100%), caption: [Kanał Hue]),
  figure(image("imgs/hsv_orig_s.png", width: 100%), caption: [Kanał Saturation]),
  figure(image("imgs/hsv_orig_v.png", width: 100%), caption: [Kanał Value]),
)

W kanale H widać ostre przejścia między czernią a bielą w obszarach czerwieni (zachód słońca i jego odbicie): sąsiednie piksele o niemal tym samym kolorze mają wartości bliskie $0$ i bliskie $255$.

#figure(
  caption: [Charakterystyczne wartości osobliwe kanałów HSV ($512 times 512$).],
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 6pt,
    [Kanał], [$sigma_1$], [$sigma_(256)$], [$sigma_(512)$], [$op("cond")(A)$],
    [Kanał Hue (H)], [$83 thin 364.73$], [$258.27$], [$0.260$], [$3.21 times 10^5$],
    [Kanał Saturation (S)], [$51 thin 399.92$], [$99.54$], [$0.132$], [$3.88 times 10^5$],
    [Kanał Value (V)], [$66 thin 380.71$], [$67.66$], [$0.013$], [$5.26 times 10^6$],
  ),
)

#wykres(
  "imgs/singular_values_hsv.png",
  [Widmo wartości osobliwych kanałów H, S, V w skali logarytmicznej (po lewej) oraz skumulowana energia widma (po prawej). Do zebrania $99%$ energii potrzeba $94$ składowych dla H, $7$ dla S i $20$ dla V (dla kanałów R, G, B odpowiednio $29$, $27$ i $10$).],
)

Widmo kanału H maleje najwolniej, więc ten kanał najtrudniej przybliżyć niskim rzędem.

== Wizualizacja kompresji HSV dla 6 kombinacji parametrów $(r, delta)$

#let hsv-rysunki(nazwa) = {
  let obraz(plik, opis) = figure(image("imgs/hsv_" + nazwa + "_" + plik + ".png", width: 100%), caption: opis)
  grid(
    columns: (1fr, 1fr, 1fr, 1fr),
    gutter: 0.6em,
    obraz("tree_h", [Drzewo H]),
    obraz("tree_s", [Drzewo S]),
    obraz("tree_v", [Drzewo V]),
    obraz("rec_rgb", [Rekonstrukcja RGB]),
  )
  grid(
    columns: (1fr, 1fr, 1fr),
    gutter: 0.6em,
    obraz("rec_h", [Kanał H]),
    obraz("rec_s", [Kanał S]),
    obraz("rec_v", [Kanał V]),
  )
}

=== HSV – przypadek 1: $r = 1$ oraz $delta = sigma_1$

#hsv-rysunki("case1")

*Wnioski analityczne:* Każdy kanał to pojedynczy liść rzędu 1. Kompresja jest bardzo silna ($"CR" = 255.75 times$), ale obraz jest nieczytelny ($"PSNR" = 15.47$ dB): widać poziome pasy w tęczowych, w tym zielonych i turkusowych, barwach oraz pionowe cienie w miejscu budynków.

=== HSV – przypadek 2: $r = 1$ oraz $delta = sigma_(512)$

#hsv-rysunki("case2")

*Wnioski analityczne:* Drzewa dzielą się prawie wszędzie do najmniejszych bloków, więc pamięci potrzeba więcej niż dla oryginału ($"CR" = 0.81 times$). Mimo to $"PSNR" = 32.30$ dB i na niebie oraz między wzgórzami widać turkusowo-zielone kropki. Przy $r = 1$ nawet liść $2 times 2$ jest tylko przybliżeniem: jeśli zawiera wartości H bliskie $0$ i bliskie $255$, daje barwy pośrednie. Bloki z takim przeskokiem to $6.4%$ pikseli, a odpowiadają za $98.1%$ błędu wnoszonego przez kanał H.

=== HSV – przypadek 3: $r = 1$ oraz $delta = sigma_(256)$

#hsv-rysunki("case3")

*Wnioski analityczne:* Obraz jest czytelny ($"CR" = 4.74 times$, oszczędność $78.9%$, $"PSNR" = 28.10$ dB), ale widać łuk turkusowych kropek na niebie, różowe kwadratowe plamy przy horyzoncie i zielonkawe obwódki w odbiciach okien. Kompresja samego H (S i V oryginalne) daje $28.93$ dB, samego S $41.99$ dB, a samego V $36.48$ dB.

=== HSV – przypadek 4: $r = 4$ oraz $delta = sigma_1$

#hsv-rysunki("case4")

*Wnioski analityczne:* Cztery składowe pozwalają rozpoznać budynki i okna, ale wokół słońca i horyzontu powstają silne tęczowe przebarwienia ($"CR" = 63.94 times$, $"PSNR" = 18.08$ dB).

=== HSV – przypadek 5: $r = 4$ oraz $delta = sigma_(512)$

#hsv-rysunki("case5")

*Wnioski analityczne:* Rekonstrukcja jest praktycznie bezstratna ($"PSNR" = 99.00$ dB, wartość ograniczona w kodzie) i nie ma przebarwień, ale drzewa zajmują ponad dwa razy więcej niż oryginał ($"CR" = 0.45 times$).

=== HSV – przypadek 6: $r = 4$ oraz $delta = sigma_(256)$

#hsv-rysunki("case6")

*Wnioski analityczne:* Krawędzie są ostre ($"CR" = 2.88 times$, oszczędność $65.3%$, $"PSNR" = 33.00$ dB), a przebarwienia słabsze niż w przypadku 3, choć nadal widoczne na niebie. Prawie cały błąd pochodzi z H: kompresja samego H daje $33.36$ dB, samego S $45.30$ dB, a samego V $44.98$ dB.

== Dobór optymalnych parametrów dla HSV

Parametry RGB Opt 1 ($r = 4$, $delta = 4 sigma_(256)$) po przeniesieniu na HSV dają tylko $25.67$ dB, dlatego dla HSV dobrano parametry osobno, tą samą metodą co dla RGB: ta sama siatka i to samo kryterium (największy CR przy $"PSNR" >= 32$ dB).

=== HSV – Opt 1: wspólny mnożnik, $r = 2$ oraz $delta = 0.75 sigma_(256)$

- *Stopień kompresji:* 3.21x (oszczędność pamięci 68.8%).
- *Jakość:* $"PSNR" = 33.09$ dB, błąd Frobeniusa $5.13%$.
- *Wniosek:* ostre krawędzie, ale na niebie i w odbiciach pozostają turkusowo-zielone kropki i obwódki.

#hsv-rysunki("opt1")

=== HSV – Opt 2: osobne progi dla kanałów, $r = 2$

Progi: $delta_H = 0.5 sigma_(256)^H$, $delta_S = 4 sigma_(256)^S$, $delta_V = 2 sigma_(256)^V$.

- *Stopień kompresji:* 4.24x (oszczędność pamięci 76.4%).
- *Jakość:* $"PSNR" = 32.09$ dB, błąd Frobeniusa $5.76%$.
- *Podział pamięci:* H $56%$, S $10%$, V $34%$ zapisanych liczb.
- *Wniosek:* ostrzejszy próg dla wrażliwego kanału H wyraźnie ogranicza przebarwienia, a luźniejsze progi dla S i V zwiększają kompresję kosztem lekko kanciastych odbić w wodzie.

#hsv-rysunki("opt2")

== Zestawienie wyników HSV i porównanie z RGB

#figure(
  caption: [Zestawienie metryk dla 8 konfiguracji HSV (PSNR i błąd Frobeniusa liczone w RGB).],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto),
    align: (left, center, right, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [Konfiguracja], [r], [Próg $delta$], [CR], [Dane [KB]], [Oszczędność], [PSNR [dB]], [Błąd Frob.],
    [Case 1], [1], [$sigma_1$], [$255.75 times$], [$24.0$], [$99.6%$], [$15.47$], [$39.01%$],
    [Case 2], [1], [$sigma_(512)$], [$0.81 times$], [$7 thin 597.2$], [$-23.7%$], [$32.30$], [$5.62%$],
    [Case 3], [1], [$sigma_(256)$], [$4.74 times$], [$1 thin 296.0$], [$78.9%$], [$28.10$], [$9.12%$],
    [Case 4], [4], [$sigma_1$], [$63.94 times$], [$96.1$], [$98.4%$], [$18.08$], [$28.89%$],
    [Case 5], [4], [$sigma_(512)$], [$0.45 times$], [$13 thin 695.1$], [$-122.9%$], [$99.00$], [$0.00%$],
    [Case 6], [4], [$sigma_(256)$], [$2.88 times$], [$2 thin 135.0$], [$65.3%$], [$33.00$], [$5.19%$],
    [Opt 1], [2], [$0.75 sigma_(256)$], [$3.21 times$], [$1 thin 915.1$], [$68.8%$], [$33.09$], [$5.13%$],
    [Opt 2], [2], [osobno dla H, S, V], [$4.24 times$], [$1 thin 450.1$], [$76.4%$], [$32.09$], [$5.76%$],
  ),
)

#figure(
  caption: [Porównanie RGB i HSV dla tych samych parametrów $(r, delta)$.],
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [Konfiguracja], [CR RGB], [CR HSV], [PSNR RGB [dB]], [PSNR HSV [dB]],
    [Case 1], [$255.75 times$], [$255.75 times$], [$17.25$], [$15.47$],
    [Case 2], [$0.81 times$], [$0.81 times$], [$39.22$], [$32.30$],
    [Case 3], [$3.49 times$], [$4.74 times$], [$35.40$], [$28.10$],
    [Case 4], [$63.94 times$], [$63.94 times$], [$20.68$], [$18.08$],
    [Case 5], [$0.45 times$], [$0.45 times$], [$99.00$], [$99.00$],
    [Case 6], [$2.30 times$], [$2.88 times$], [$43.30$], [$33.00$],
  ),
)

Przy tych samych parametrach CR obu wariantów może się różnić, dlatego porównano też najlepszy PSNR osiągalny przy zadanym minimalnym stopniu kompresji (w obu przestrzeniach wspólny mnożnik $m$ i ta sama siatka parametrów):

#figure(
  caption: [Najlepszy znaleziony PSNR przy stopniu kompresji co najmniej równym podanemu.],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [CR co najmniej], [$2$], [$3$], [$4$], [$5$], [$7$], [$10$], [$20$],
    [PSNR RGB [dB]], [$46.23$], [$37.02$], [$32.82$], [$30.42$], [$27.52$], [$26.37$], [$21.03$],
    [PSNR HSV [dB]], [$40.16$], [$33.09$], [$29.53$], [$26.85$], [$25.28$], [$23.13$], [$19.04$],
  ),
)

W przeszukanej siatce, przy wspólnym mnożniku, RGB daje wyższy PSNR niż HSV na każdym z tych poziomów kompresji. Główną przyczyną jest kanał H: jego cykliczność tworzy sztuczne nieciągłości, które źle przybliża niski rząd. Osobne progi dla kanałów (HSV Opt 2) zmniejszają ten problem: $"CR" = 4.24 times$ przy $32.09$ dB, wobec $"CR" = 4.95 times$ przy $32.14$ dB dla RGB Opt 2.

= Wnioski końcowe

- *Skuteczność reprezentacji H-macierzowej w kompresji obrazu:* zastosowanie drzewa czwórkowego z testem dopuszczalności $sigma_(r+1) < delta$ pozwala na automatyczne różnicowanie stopnia kompresji w zależności od lokalnej gładkości obrazu. Jednolite obszary nieba i wody kompresują się w dużych blokach ($64 times 64$, $32 times 32$) przy użyciu zaledwie kilku wektorów osobliwych, podczas gdy krawędzie architektury dzielą się głębiej, zachowując ostrość detali.

- *Rola rzędu liścia $r$ i progu tolerancji $delta$:*
  - wybór $delta = sigma_1$ redukuje drzewo do pojedynczego bloku, dając olbrzymią kompresję ($"CR" > 60 times$), lecz zbyt niską jakość ($"PSNR" approx 17 - 20$ dB),
  - wybór $delta = sigma_(512)$ powoduje nadmierny podział drzewa na mikroliście $2 times 2$, których zapis w postaci $U$, $V$ i wartości osobliwych wymaga więcej liczb niż sam blok, więc dane zajmują więcej niż oryginał ($"CR" < 1$),
  - przy kryterium $"PSNR" >= 32$ dB najlepsze wyniki w przeszukanej siatce daje próg powiązany z medianą widma $delta approx (2 - 6) dot sigma_(256)$: Opt 1 ($r=4$, wspólny mnożnik) i Opt 2 ($r=2$, osobne mnożniki) zmniejszają rozmiar danych o ok. $77 - 80%$ ($"CR" approx 4.4 - 5.0 times$) przy $"PSNR" = 32.82$ dB dla Opt 1 i $32.14$ dB dla Opt 2.

- *RGB a HSV:* kompresja kanałów HSV działa, ale przy wspólnym sposobie doboru progu daje gorszy kompromis jakości i kompresji niż RGB. Ograniczeniem jest cykliczny kanał H, którego nieciągłość na granicy $0$ i $255$ powoduje turkusowo-zielone przebarwienia. Osobne progi dla kanałów (ostry dla H, luźne dla S i V) pozwalają uzyskać $"CR" = 4.24 times$ przy $32.09$ dB, nadal poniżej RGB Opt 2 ($"CR" = 4.95 times$ przy $32.14$ dB).

- *Zgodność numeryczna:* wartości osobliwe wyznaczone przez `faer` zgadzają się z NumPy oraz GNU Octave (LAPACK) na poziomie precyzji maszynowej (błąd względny nie większy niż $2 times 10^(-15)$) dla macierzy $4 times 4$, wycinka $16 times 16$ oraz pełnych kanałów $512 times 512$.
