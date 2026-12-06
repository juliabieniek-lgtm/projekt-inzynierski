# Analiza danych Wisconsin – projekt inżynierski

Repozytorium zawiera implementację w języku R oraz skrypty analityczne porównujące 
trzy statystyczne metody wyznaczania obszarów niepewności w klasyfikacji diagnostycznej 
(**Grey Zone**, **Uncertain Interval**, **JE-UB**) dla ciągłych wyników z regresji 
logistycznej (selekcja AIC oraz regularyzacja Ridge).

## Struktura projektu

```text
.
├── projekt.Rproj                 # Plik projektu RStudio (ustawia katalog roboczy)
├── analiza_wisconsin.R           # Główny skrypt uruchamiający całą analizę
├── modele.R                      # Dopasowanie modeli skoringowych (AIC i Ridge)
├── funkcje.R                     # Funkcje pomocnicze, metryki i ocena przedziałów
├── metody/
│   ├── gz.R                      # Implementacja metody Grey Zone (GZ)
│   ├── ui.R                      # Implementacja metody Uncertain Interval (UI)
│   └── jeub.R                    # Implementacja metody JE-UB (warianty KB i ED)
├── data/
│   └── breast_cancer_wisconsin.csv  # Zbiór wejściowy (569 obserwacji, 30 cech)
└── wyniki/                       # Katalog generowany automatycznie po uruchomieniu
    ├── tables/                   # Tabele wynikowe (.csv)
    ├── figures/                  # Wykresy (.pdf)
    └──  latex/                   # Gotowe tabele do pracy (.tex)
```

## Wymagania i uruchomienie

Projekt wymaga środowiska **R** (zalecane otwarcie przez plik `projekt.Rproj` w 
RStudio, aby ścieżki względne działały poprawnie) oraz dwóch pakietów zewnętrznych:

```r
install.packages(c("glmnet", "UncertainInterval"))
```

Uruchomienie całej analizy w RStudio:

```r
source("analiza_wisconsin.R")
```

Alternatywnie z poziomu terminala (w katalogu głównym projektu):

```bash
Rscript analiza_wisconsin.R
```

## Przebieg analizy i przyjęte parametry

1. **Podział danych (`set.seed(2026)`):** Warstwowy podział 569 obserwacji ze zbioru 
`data/breast_cancer_wisconsin.csv` (`B` = 0, `M` = 1) na zbiór treningowy (60%, $n = 341$), 
walidacyjny (20%, $n = 113$) i testowy (20%, $n = 115$).
2. **Modele skoringowe (na treningu):** Regresja logistyczna z krokowym doborem 
cech według AIC oraz regresja Ridge (`glmnet`, 10-krotna walidacja krzyżowa z 
`set.seed(2027)` na rozszerzonej siatce $\lambda$). Jako wynik diagnostyczny $Z$
przyjmowany jest liniowy predyktor obu modeli.
3. **Wyznaczanie obszarów niepewności (na walidacji):**
   * **UI (`UI_normal`, `UI_kernel`):** docelowa czułość i swoistość wewnątrz 
   przedziału równa `0.55` (tryb `select = "nearest"`, punkt centralny $C$ z 
   przecięcia gęstości jądrowych).
   * **GZ (`GZ`, `GZ_95_98` oraz analiza wrażliwości):** wariant podstawowy 
   `PPV = 0.70, NPV = 0.90` (dla analizowanego zbioru nie daje niepustej strefy), 
   pośredni `0.90 / 0.95` oraz eksploracyjny rygorystyczny `0.95 / 0.98`.
   * **JE-UB (`JEUB_KB`, `JEUB_ED`):** maksymalizacja empirycznej entropii łącznej 
   $(D, Y_c)$ na skończonym obszarze nakładania się rozkładów.
4. **Ocena i eksport (na teście):** Obliczenie liczby przypadków nierozstrzygniętych, 
błędów FN i FP oraz miar jakości poza strefą (w odniesieniu do klasyfikacji 
bez strefy opartej na indeksie Youdena) i zapis plików do folderu `wyniki/`.