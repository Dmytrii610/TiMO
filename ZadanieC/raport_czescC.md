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

Porównanie [`casadi_podstawy/przyklad_nlpsol.m`](casadi_podstawy/przyklad_nlpsol.m) i [`casadi_podstawy/przyklad_opti.m`](casadi_podstawy/przyklad_opti.m) z ich odpowiednikami w [`matlab_podstawy/`](matlab_podstawy/) pokazuje różnicę w zapisie, natomiast [`przyklad_wyrazenia_i_ad.m`](casadi_podstawy/przyklad_wyrazenia_i_ad.m) uwypukla mechanizm automatycznego różniczkowania (AD), który odróżnia CasADi od klasycznych solverów numerycznych.

---

## 3. Testy i porównanie narzędzi dla dyskretnych układów dynamicznych (Grupa 4)

Zadania optymalizacji dla układów dynamicznych dyskretnych w czasie opisuje się równaniem różnicowym $x_{k+1} = f(x_k, u_k)$ dla kroków $k = 0, \dots, N-1$, z zadanym stanem początkowym $x_0$, ograniczeniami na stan i sterowanie oraz wskaźnikiem jakości $J(x, u)$. W obu narzędziach zastosowano sformułowanie **Direct Multiple Shooting**, w którym zmiennymi decyzyjnymi są jednocześnie stany $x_0, \dots, x_N$ i sterowania $u_0, \dots, u_{N-1}$, a równania dynamiki stanowią ograniczenia równościowe.

### 3.1. Wybrane problemy testowe

Do bezpośredniego porównania **MATLAB Optimization Toolbox** oraz **CasADi** wybrano dwa reprezentatywne układy dyskretne — liniowy (prowadzący do wypukłego zadania QP) oraz nieliniowy (prowadzący do niewypukłego zadania NLP). Każda kombinacja problemu i narzędzia została zaimplementowana w osobnym pliku w folderze [`testy_dynamiczne/`](testy_dynamiczne/):

#### Problem 1 – Układ liniowy: dyskretny oscylator tłumiony (masa–sprężyna–tłumik)
* **Równanie różnicowe** ($T_s = 0{,}1\text{ s}$, wektor stanu $x_k = [p_k,\; v_k]^T$, sterowanie $u_k$):
  $$x_{k+1} = \begin{bmatrix} 1 & 0{,}1 \\ -0{,}1 & 0{,}98 \end{bmatrix} x_k + \begin{bmatrix} 0 \\ 0{,}1 \end{bmatrix} u_k$$
* **Stan początkowy i horyzont:** $x_0 = [2{,}0;\; 0{,}0]^T$, $N = 50$ ($5{,}0\text{ s}$).
* **Funkcja celu (kwadratowa):**
  $$J = \sum_{k=0}^{N-1} \left( 10\,p_k^2 + v_k^2 + 0{,}5\,u_k^2 \right) + 50\,p_N^2 + 10\,v_N^2$$
* **Ograniczenia:** $|v_k| \le 1{,}5$, $|u_k| \le 1{,}5$ oraz równania dynamiki w każdym kroku.
* **Implementacje:** [`testy_dynamiczne/liniowy_matlab.m`](testy_dynamiczne/liniowy_matlab.m) (`quadprog`) oraz [`testy_dynamiczne/liniowy_casadi.m`](testy_dynamiczne/liniowy_casadi.m) (`qpsol` + `qrqp`).

#### Problem 2 – Układ nieliniowy: dyskretny model drapieżnik–ofiara z kontrolowanym odłowem
* **Równania różnicowe (dyskretne z natury — krok $k$ oznacza kolejny sezon/pokolenie, stan $x_k = [x_{1,k},\; x_{2,k}]^T$, gdzie $x_1$ to populacja ofiar, $x_2$ to populacja drapieżników, a $u_k$ to kontrolowany odłów ofiar):**
  $$x_{1,k+1} = x_{1,k} + 0{,}6\,x_{1,k}\!\left(1 - \frac{x_{1,k}}{10}\right) - 0{,}15\,x_{1,k}x_{2,k} - u_k$$
  $$x_{2,k+1} = 0{,}75\,x_{2,k} + 0{,}05\,x_{1,k}x_{2,k}$$
  Układ zawiera nieliniowy człon wzrostu logistycznego ($x_{1,k}^2$) oraz dwuliniowe sprzężenie między populacjami ($x_{1,k}x_{2,k}$) i nie wymaga żadnej dyskretyzacji modelu ciągłego.
* **Stan początkowy, cel i horyzont:** $x_0 = [8{,}0;\; 0{,}8]^T$, docelowy stan równowagi ekosystemu $x_{\text{ref}} = [5{,}0;\; 1{,}5]^T$, horyzont $N = 60$ sezonów.
* **Funkcja celu:**
  $$J = \sum_{k=0}^{N-1} \left( 10(x_{1,k} - 5)^2 + 20(x_{2,k} - 1{,}5)^2 + 2\,u_k^2 \right) + 100(x_{1,N} - 5)^2 + 200(x_{2,N} - 1{,}5)^2$$
* **Ograniczenia:** ochrona przed wymarciem gatunków ($x_{1,k} \ge 0{,}5$, $x_{2,k} \ge 0{,}2$), nieujemny i ograniczony odłów ($0 \le u_k \le 1{,}5$) oraz równania różnicowe populacji w każdym sezonie.
* **Implementacje:** [`testy_dynamiczne/nieliniowy_matlab.m`](testy_dynamiczne/nieliniowy_matlab.m) (`fmincon`) oraz [`testy_dynamiczne/nieliniowy_casadi.m`](testy_dynamiczne/nieliniowy_casadi.m) (`casadi.Opti` + `ipopt`).

---

### 3.2. Porównanie narzędzi w Problemie 1 (układ liniowy – QP)

* **Jakość rozwiązania:** Ponieważ problem jest ściśle wypukłym zadaniem programowania kwadratowego (QP), oba narzędzia (`quadprog` oraz `qpsol`/`qrqp`) znajdują to samo **minimum globalne** — identyczną trajektorię stanu $x_k$, sterowanie $u_k$ oraz wartość wskaźnika jakości $J^*$, z błędem spełnienia równań dynamiki na poziomie precyzji maszynowej ($\sim 10^{-15}$).
* **Wygoda implementacji:**
  * W **MATLAB Optimization Toolbox** (`liniowy_matlab.m`) konieczne jest ręczne złożenie blokowo-diagonalnej macierzy kosztu $H$ oraz rzadkiej macierzy ograniczeń równościowych $A_{\text{eq}}$ wraz z indeksowaniem pozycji zmiennych $x_k$ i $u_k$ w jednym wektorze $z$. Przy zmianie struktury modelu wymaga to ręcznej modyfikacji indeksów.
  * W **CasADi** (`liniowy_casadi.m`) dynamika zapisywana jest naturalnie w pętli `X(:, k+1) - (A*X(:, k) + B*U(:, k))`, a macierze zadania QP są wyodrębniane automatycznie z grafu symbolicznego.
* **Wydajność:** Dla małych i średnich horyzontów ($N \approx 20\text{–}100$) `quadprog` działa bezpośrednio na macierzach w pamięci bez fazy budowania grafu symbolicznego, osiągając czasy rzędu pojedynczych milisekund. CasADi ma niewielki jednorazowy narzut budowy solvera (`czas_budowy`), lecz samo rozwiązanie (`czas_rozw`) jest również milisekundowe — co szczególnie procentuje w sterowaniu MPC, gdy ten sam solver wywołuje się wielokrotnie w pętli.

---

### 3.3. Porównanie narzędzi w Problemie 2 (układ nieliniowy – NLP)

* **Różniczkowanie i skalowanie z horyzontem $N$:** Tu uwidacznia się zasadnicza różnica paradygmatów opisanych w rozdziałach 1 i 2. Dla $N = 60$ sezonów zadanie ma $3N + 2 = 182$ zmienne decyzyjne oraz $2N = 120$ nieliniowych ograniczeń równościowych (z równaniami populacji).
  * W **MATLAB Optimization Toolbox** (`nieliniowy_matlab.m`) solver `fmincon` traktuje funkcję celu i `ograniczenia_dynamiki` jako czarną skrzynkę i domyślnie przybliża jakobian ograniczeń różnicami skończonymi. Każda iteracja wymaga setek wywołań funkcji ograniczeń (`output.funcCount` rośnie szybko wraz z $N$), a bez ręcznego dostarczenia analitycznego, rzadkiego jakobianu czas obliczeń rośnie wielomianowo z długością horyzontu $N$.
  * W **CasADi** (`nieliniowy_casadi.m`) symboliczny zapis równań różnicowych pozwala na automatyczne wyznaczenie dokładnego gradientu, rzadkiego jakobianu ograniczeń oraz rzadkiego hesjanu lagranżjanu metodą AD. Solver **IPOPT** bezpośrednio wykorzystuje tę strukturę rzadką, dzięki czemu zbiega w kilkunastu–kilkudziesięciu iteracjach w ułamku sekundy, a czas obliczeń skaluje się niemal liniowo z $N$.
* **Czytelność kodu:** Zapis w `casadi.Opti` (`opti.subject_to(X(:, k+1) == krok_populacji(...))`) jest znacznie krótszy i mniej podatny na błędy indeksowania niż ręczne pakowanie i rozpakowywanie wektora `z` przez `reshape` w `fmincon`.

---

### 3.4. Podsumowanie i wybór najlepszych narzędzi (Grupa 4)

| Kryterium | Układ liniowy (QP) | Układ nieliniowy (NLP) |
| :--- | :--- | :--- |
| **MATLAB Optimization Toolbox** | `quadprog` — bardzo szybki, globalnie optymalny, brak zewnętrznych zależności; wymaga ręcznego składania macierzy $H, A_{\text{eq}}$. | `fmincon` — akceptowalny dla krótkich horyzontów $N$, ale wolny dla dużych $N$ z powodu różnic skończonych i gęstej algebry liniowej. |
| **CasADi** | `qpsol` (`qrqp` / `OSQP`) — identyczny wynik globalny, czytelniejszy zapis dynamiki, świetny do wielokrotnego wywoływania (MPC). | `Opti` / `nlpsol` + `IPOPT` — **zdecydowanie szybszy i lepiej skalujący się** dzięki dokładnemu AD i rzadkości jakobianu/hesjanu. |
| **Rekomendowane narzędzie** | **MATLAB `quadprog`** (proste zadania offline w MATLAB-ie) lub **CasADi + `OSQP`/`qrqp`** (sterowanie MPC i częste zmiany modelu). | **CasADi + `IPOPT`** (jednoznaczny zwycięzca dla nieliniowych dyskretnych układów dynamicznych). |

**Wniosek końcowy dla Grupy 4:** Do optymalizacji **liniowych** układów dyskretnych z kwadratową funkcją celu w pełni wystarczający i bardzo wydajny jest **`quadprog`** z MATLAB Optimization Toolbox. Natomiast dla **nieliniowych** układów opisanych równaniami różnicowymi (szczególnie przy dłuższym horyzoncie $N$, ograniczeniach stanu lub wymaganiach czasu rzeczywistego) zdecydowanie najlepszym narzędziem jest **CasADi w połączeniu z solverem IPOPT**, które łączy czytelność zapisu z dokładnym automatycznym różniczkowaniem i pełnym wykorzystaniem rzadkiej struktury problemu.


