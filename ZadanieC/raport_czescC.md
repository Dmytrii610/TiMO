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

### 1.2. Podstawowe funkcjonalności i przykłady

Poniżej zestawiono główne klasy problemów obsługiwane przez toolbox wraz z minimalnymi, samodzielnymi funkcjami demonstracyjnymi w folderze [`matlab_podstawy/`](matlab_podstawy/). Każdy plik prezentuje jedną funkcjonalność:

| Funkcjonalność / klasa problemu | Funkcja MATLAB | Opis | Plik testowy |
| :--- | :--- | :--- | :--- |
| Programowanie liniowe (LP) | `linprog` | Minimalizacja liniowej funkcji celu $f^T x$ przy ograniczeniach liniowych $Ax \le b$ i granicach $lb \le x \le ub$. | [`matlab_podstawy/przyklad_linprog.m`](matlab_podstawy/przyklad_linprog.m) |
| Programowanie kwadratowe (QP) | `quadprog` | Minimalizacja kwadratowej funkcji celu $\frac{1}{2}x^T H x + f^T x$ z ograniczeniami liniowymi i granicami. | [`matlab_podstawy/przyklad_quadprog.m`](matlab_podstawy/przyklad_quadprog.m) |
| Optymalizacja nieliniowa bez ograniczeń | `fminunc` | Minimalizacja gładkiej funkcji nieliniowej $f(x)$ przekazywanej jako uchwyt funkcji, startując z punktu `x0`. | [`matlab_podstawy/przyklad_fminunc.m`](matlab_podstawy/przyklad_fminunc.m) |
| Optymalizacja nieliniowa z ograniczeniami (NLP) | `fmincon` | Minimalizacja funkcji nieliniowej $f(x)$ przy ograniczeniach liniowych, granicach oraz nieliniowych ograniczeniach $c(x) \le 0$, $c_{eq}(x) = 0$ w osobnej funkcji `nonlcon`. | [`matlab_podstawy/przyklad_fmincon.m`](matlab_podstawy/przyklad_fmincon.m) |
| Zapis deklaratywny (*problem-based*) | `optimproblem`, `optimvar`, `solve` | Alternatywny, czytelniejszy sposób definicji tego samego zadania co w `przyklad_fmincon.m` bez ręcznego pakowania ograniczeń do postaci kanonicznej. | [`matlab_podstawy/przyklad_problem_based.m`](matlab_podstawy/przyklad_problem_based.m) |

---

## 2. CasADi

### 2.1. Główna idea i paradygmat działania

**CasADi** (*Computer algebra system with Automatic Differentiation*) to otwarte narzędzie (dostępne w MATLAB-ie, Pythonie i C++) do optymalizacji nieliniowej oraz optymalnego sterowania. W odróżnieniu od klasycznego podejścia numerycznego „czarnej skrzynki”, CasADi opiera się na **podejściu symbolicznym typu „białej skrzynki” (grafy obliczeniowe)**:

* **Symboliczne grafy wyrażeń:** Użytkownik definiuje zmienne symboliczne (`SX` lub `MX`) i zapisuje funkcję celu oraz ograniczenia w postaci wyrażeń algebraicznych. CasADi przechowuje pełną strukturę matematyczną obliczeń w postaci skierowanego grafu acyklicznego (DAG), który może być następnie kompilowany do szybkiej funkcji wykonywalnej (`Function`, a nawet generowanego kodu C).
* **Automatyczne różniczkowanie (AD) jako fundament:** Dzięki znajomości grafu obliczeniowego CasADi wyznacza dokładne gradienty, jakobiany i hesjany (z precyzją maszynową) w sposób całkowicie automatyczny — bez błędów aproksymacji i narzutu czasowego różnic skończonych oraz bez konieczności ręcznego wyprowadzania pochodnych.
* **Natywne wykrywanie i wykorzystanie rzadkości (sparsity):** Wszystkie macierze w CasADi są z natury **rzadkie**. Analizując graf wyrażeń, CasADi samoczynnie wykrywa wzorzec rzadkości jakobianu i hesjanu i przekazuje go bezpośrednio do solvera — co ma kluczowe znaczenie w dużych problemach o strukturze łańcuchowej (np. w wielokrokowych układach dynamicznych).
* **Jednolity interfejs do zewnętrznych solverów:** CasADi samo w sobie nie jest jednym solverem, lecz warstwą modelowania i różniczkowania, która łączy się z wyspecjalizowanymi zewnętrznymi solverami numerycznymi — m.in. **IPOPT** (dla NLP) czy **OSQP / qpOASES / qrqp** (dla QP).

CasADi udostępnia dwa główne sposoby budowania zadań optymalizacji:

1. **Interfejs niskopoziomowy (`SX`/`MX` + `qpsol`/`nlpsol`)** — jawna konstrukcja struktury problemu (`x`, `f`, `g`) i wektorów ograniczeń (`lbx`, `ubx`, `lbg`, `ubg`), dająca pełną kontrolę nad wydajnością i ponownym użyciem solvera.
2. **Interfejs wysokopoziomowy (`Opti`)** — zwięzły zapis deklaratywny (`variable`, `minimize`, `subject_to`, `solve`), bardzo czytelny podczas prototypowania, a korzystający pod spodem z tego samego silnika AD i tych samych rzadkich solverów.

---

### 2.2. Podstawowe funkcjonalności i przykłady

Poniżej zestawiono podstawowe elementy CasADi wraz z minimalnymi funkcjami w folderze [`casadi_podstawy/`](casadi_podstawy/) (wymagającymi dodania biblioteki CasADi do ścieżki MATLAB-a). Każdy plik prezentuje jedną funkcjonalność, a przykłady QP i NLP rozwiązują te same zadania co w [`matlab_podstawy/`](matlab_podstawy/), ułatwiając bezpośrednie porównanie:

| Funkcjonalność | Elementy CasADi | Opis | Plik testowy |
| :--- | :--- | :--- | :--- |
| Wyrażenia symboliczne i AD | `SX.sym`, `hessian`, `Function` | Budowa grafu funkcji $f(x)$, automatyczne wyznaczenie dokładnego gradientu i hesjanu oraz ewaluacja w punkcie. | [`casadi_podstawy/przyklad_wyrazenia_i_ad.m`](casadi_podstawy/przyklad_wyrazenia_i_ad.m) |
| Programowanie kwadratowe (QP) | `qpsol` (`qrqp`) | Rozwiązanie tego samego zadania QP co w `przyklad_quadprog.m` z wykorzystaniem symbolicznego zapisu funkcji celu i ograniczeń. | [`casadi_podstawy/przyklad_qpsol.m`](casadi_podstawy/przyklad_qpsol.m) |
| NLP — interfejs niskopoziomowy | `nlpsol` (`ipopt`) | Rozwiązanie tego samego zadania NLP co w `przyklad_fmincon.m` przez strukturę `struct('x', x, 'f', f, 'g', g)` i solver IPOPT. | [`casadi_podstawy/przyklad_nlpsol.m`](casadi_podstawy/przyklad_nlpsol.m) |
| NLP — interfejs wysokopoziomowy | `casadi.Opti` (`ipopt`) | Deklaratywny zapis tego samego zadania NLP (`minimize`, `subject_to`), stanowiący odpowiednik `przyklad_problem_based.m`. | [`casadi_podstawy/przyklad_opti.m`](casadi_podstawy/przyklad_opti.m) |
| Automatyczne wykrywanie rzadkości | `jacobian`, `sparsity` | Demonstracja automatycznego rozpoznania pasmowej struktury jakobianu dla łańcucha zależności $g_k(x) = x_{k+1} - x_k^2$. | [`casadi_podstawy/przyklad_rzadkosc.m`](casadi_podstawy/przyklad_rzadkosc.m) |

Porównanie [`casadi_podstawy/przyklad_nlpsol.m`](casadi_podstawy/przyklad_nlpsol.m) i [`casadi_podstawy/przyklad_opti.m`](casadi_podstawy/przyklad_opti.m) z ich odpowiednikami w [`matlab_podstawy/`](matlab_podstawy/) pokazuje różnicę w zapisie, natomiast [`przyklad_wyrazenia_i_ad.m`](casadi_podstawy/przyklad_wyrazenia_i_ad.m) oraz [`przyklad_rzadkosc.m`](casadi_podstawy/przyklad_rzadkosc.m) uwypuklają mechanizmy (AD i automatyczną analizę rzadkości), które odróżniają CasADi od klasycznych solverów numerycznych.

