# Część C – Narzędzia do optymalizacji i układy dynamiczne (Grupa 4)

## 1. MATLAB Optimization Toolbox

### 1.1. Główna idea i paradygmat działania

**MATLAB Optimization Toolbox** to zestaw wyspecjalizowanych **solverów numerycznych**, zaprojektowanych jako rozszerzenie klasycznego środowiska macierzowego MATLAB-a. Jego fundamentalną cechą jest **podejście numeryczne typu „czarnej skrzynki” (black-box)**:

* **Ewaluacja numeryczna funkcji:** Użytkownik przekazuje funkcję celu oraz nieliniowe ograniczenia jako zwykłe uchwyty do funkcji MATLAB-a (`@f`, `@nonlcon`). Solver nie analizuje wewnętrznej struktury algebraicznej tych wyrażeń — w kolejnych iteracjach jedynie wywołuje je dla kolejnych punktów próbnych $x_k$ i otrzymuje wartości liczbowe.
* **Różniczkowanie numeryczne jako domyślny mechanizm:** Ponieważ solver nie zna symbolicznej postaci funkcji, pochodne (gradienty, jakobiany, hesjany) są domyślnie przybliżane metodą **różnic skończonych** (co wymaga wielokrotnych wywołań funkcji celu w każdej iteracji). Podanie dokładnych pochodnych jest możliwe, ale wymaga ich ręcznego wyznaczenia i zakodowania przez użytkownika.
* **Podział na dedykowane solvery według klasy problemu:** Zamiast jednego uniwersalnego reprezentanta problemu, toolbox udostępnia osobne funkcje dla każdej klasy zadań (LP, QP, NLP bez ograniczeń, NLP z ograniczeniami itd.), przyjmujące dane w sztywnej postaci kanonicznej (macierze `H`, `f`, `A`, `b`, `Aeq`, `beq`, wektory granic `lb`, `ub` oraz uchwyty funkcji).
* **Domyślna gęsta algebra liniowa:** W typowym użyciu macierze problemu i przybliżenia pochodnych są traktowane jako gęste; wykorzystanie struktury rzadkiej (sparsity) wymaga jawnego zdefiniowania macierzy rzadkich lub wzorców rzadkości przez użytkownika.

Toolbox oferuje dwa sposoby zapisu zadania:
1. **Podejście *solver-based*** (klasyczne) — bezpośrednie wywołanie wybranego solvera z macierzami i uchwytami funkcji.
2. **Podejście *problem-based*** (deklaratywne) — zapis problemu za pomocą obiektów `optimproblem` i `optimvar` w czytelnej notacji algebraicznej; pod spodem MATLAB automatycznie tłumaczy tak zapisane zadanie na postać kanoniczną i uruchamia odpowiedni wbudowany solver numeryczny.

Konfiguracja wszystkich solverów (wybór algorytmu, tolerancje, maksymalna liczba iteracji, poziom logowania) odbywa się jednolicie przez obiekt `optimoptions`, a wynik zawiera punkt optymalny `x`, wartość funkcji celu `fval` oraz flagę zbieżności `exitflag`.

---

### 1.2. Podstawowe funkcjonalności i minimalistyczne przykłady

Poniżej zestawiono główne klasy problemów obsługiwane przez toolbox wraz z minimalnymi, samodzielnymi funkcjami demonstracyjnymi w folderze [`matlab_podstawy/`](matlab_podstawy/). Każdy plik prezentuje jedną funkcjonalność:

| Funkcjonalność / klasa problemu | Funkcja MATLAB | Opis | Plik testowy |
| :--- | :--- | :--- | :--- |
| Programowanie liniowe (LP) | `linprog` | Minimalizacja liniowej funkcji celu $f^T x$ przy ograniczeniach liniowych $Ax \le b$ i granicach $lb \le x \le ub$. | [`matlab_podstawy/przyklad_linprog.m`](matlab_podstawy/przyklad_linprog.m) |
| Programowanie kwadratowe (QP) | `quadprog` | Minimalizacja kwadratowej funkcji celu $\frac{1}{2}x^T H x + f^T x$ z ograniczeniami liniowymi i granicami. | [`matlab_podstawy/przyklad_quadprog.m`](matlab_podstawy/przyklad_quadprog.m) |
| Optymalizacja nieliniowa bez ograniczeń | `fminunc` | Minimalizacja gładkiej funkcji nieliniowej $f(x)$ przekazywanej jako uchwyt funkcji, startując z punktu `x0`. | [`matlab_podstawy/przyklad_fminunc.m`](matlab_podstawy/przyklad_fminunc.m) |
| Optymalizacja nieliniowa z ograniczeniami (NLP) | `fmincon` | Minimalizacja funkcji nieliniowej $f(x)$ przy ograniczeniach liniowych, granicach oraz nieliniowych ograniczeniach $c(x) \le 0$, $c_{eq}(x) = 0$ w osobnej funkcji `nonlcon`. | [`matlab_podstawy/przyklad_fmincon.m`](matlab_podstawy/przyklad_fmincon.m) |
| Zapis deklaratywny (*problem-based*) | `optimproblem`, `optimvar`, `solve` | Alternatywny, czytelniejszy sposób definicji tego samego zadania co w `przyklad_fmincon.m` bez ręcznego pakowania ograniczeń do postaci kanonicznej. | [`matlab_podstawy/przyklad_problem_based.m`](matlab_podstawy/przyklad_problem_based.m) |

Zachęcamy do uruchomienia powyższych plików w MATLAB-ie (np. wywołując `przyklad_fmincon()` i `przyklad_problem_based()` w oknie poleceń) — zestawienie tych dwóch ostatnich przykładów bezpośrednio ilustruje różnicę między podejściem *solver-based* a *problem-based*.
