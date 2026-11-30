function wynik = nieliniowy_casadi(N, rysuj)
% NIELINIOWY_CASADI Sterowanie dyskretnym ukladem drapieznik-ofiara w CasADi (Opti + IPOPT).
%
% Rozwiazuje dokladnie ten sam problem co nieliniowy_matlab.m:
%   x1_{k+1} = x1_k + 0.6*x1_k*(1 - x1_k/10) - 0.15*x1_k*x2_k - u_k
%   x2_{k+1} = 0.75*x2_k + 0.05*x1_k*x2_k
%   min  sum_{k=0}^{N-1} (10*(x1_k - 5)^2 + 20*(x2_k - 1.5)^2 + 2*u_k^2)
%        + 100*(x1_N - 5)^2 + 200*(x2_N - 1.5)^2
%   p.o. x_0 = [8.0; 0.8],  x1_k >= 0.5,  x2_k >= 0.2,  0 <= u_k <= 1.5
%
% Uzycie:
%   wynik = nieliniowy_casadi()          % domyslnie N = 60, rysuj = (nargout == 0)
%   wynik = nieliniowy_casadi(80, true)

    import casadi.*

    if nargin < 1 || isempty(N),     N = 60; end
    if nargin < 2 || isempty(rysuj), rysuj = (nargout == 0); end

    % Parametry modelu (identyczne z nieliniowy_matlab.m)
    p.r   = 0.6;
    p.K   = 10.0;
    p.a   = 0.15;
    p.d   = 0.25;
    p.b   = 0.05;
    x0    = [8.0; 0.8];
    x_ref = [5.0; 1.5];

    t_start = tic;

    % Definicja problemu w interfejsie Opti (Direct Multiple Shooting)
    opti  = casadi.Opti();
    X_sym = opti.variable(2, N + 1);
    U_sym = opti.variable(1, N);

    % Funkcja celu
    J_sym = 0;
    for k = 1:N
        x1_k = X_sym(1, k);
        x2_k = X_sym(2, k);
        u_k  = U_sym(k);
        J_sym = J_sym + 10 * (x1_k - x_ref(1))^2 + 20 * (x2_k - x_ref(2))^2 + 2 * u_k^2;
    end
    J_sym = J_sym + 100 * (X_sym(1, N+1) - x_ref(1))^2 + 200 * (X_sym(2, N+1) - x_ref(2))^2;
    opti.minimize(J_sym);

    % Warunek poczatkowy i rownania roznicowe populacji
    opti.subject_to(X_sym(:, 1) == x0);
    for k = 1:N
        opti.subject_to(X_sym(:, k+1) == krok_populacji(X_sym(:, k), U_sym(k), p));
    end

    % Ograniczenia przedzialowe
    opti.subject_to(0.5 <= X_sym(1, :) <= 15.0);
    opti.subject_to(0.2 <= X_sym(2, :) <= 10.0);
    opti.subject_to(0.0 <= U_sym       <= 1.5);

    % Punkt startowy (identyczny z nieliniowy_matlab.m)
    opti.set_initial(X_sym(1, :), linspace(x0(1), x_ref(1), N + 1));
    opti.set_initial(X_sym(2, :), linspace(x0(2), x_ref(2), N + 1));
    opti.set_initial(U_sym, 0.375);

    opts = struct( ...
        'ipopt',      struct('print_level', 0, 'max_iter', 500), ...
        'print_time', false);
    opti.solver('ipopt', opts);

    czas_budowy = toc(t_start);

    % Rozwiazanie NLP przez IPOPT (z dokladnymi rzadkimi pochodnymi AD z CasADi)
    t_solve = tic;
    sol = opti.solve();
    czas_rozw = toc(t_solve);

    X     = sol.value(X_sym);
    U     = sol.value(U_sym);
    fval  = sol.value(J_sym);
    stats = sol.stats();

    % Sprawdzenie bledu rownan dynamiki
    blad_dyn = 0;
    for k = 1:N
        res_k = X(:, k+1) - krok_populacji(X(:, k), U(k), p);
        blad_dyn = max(blad_dyn, max(abs(res_k)));
    end

    wynik = struct( ...
        'narzedzie',   'CasADi Opti (IPOPT)', ...
        'N',           N, ...
        'X',           X, ...
        'U',           U, ...
        'J',           fval, ...
        'czas_budowy', czas_budowy, ...
        'czas_rozw',   czas_rozw, ...
        'czas',        czas_budowy + czas_rozw, ...
        'iter',        stats.iter_count, ...
        'status',      stats.return_status, ...
        'blad_dyn',    blad_dyn);

    fprintf('[Nieliniowy | CasADi IPOPT] N=%d, J=%.4f, iter=%d, czas=%.4f s (rozw=%.4f s), blad_dyn=%.2e\n', ...
        N, wynik.J, wynik.iter, wynik.czas, wynik.czas_rozw, wynik.blad_dyn);

    if rysuj
        kX = 0:N;
        kU = 0:N-1;
        figure('Name', 'Uklad nieliniowy (drapieznik-ofiara) - CasADi IPOPT');
        subplot(2, 1, 1);
        plot(kX, X(1, :), 'LineWidth', 1.5); hold on;
        plot(kX, X(2, :), '--', 'LineWidth', 1.5);
        yline(x_ref(1), ':b'); yline(x_ref(2), ':r');
        grid on; ylabel('Populacja'); legend('x_1 (ofiary)', 'x_2 (drapiezniki)');
        title(sprintf('Drapieznik-ofiara - CasADi IPOPT (N = %d, J = %.2f, t = %.3f s)', ...
            N, wynik.J, wynik.czas_rozw));

        subplot(2, 1, 2);
        stairs(kU, U, 'LineWidth', 1.5); hold on;
        yline(1.5, ':r'); yline(0, ':k');
        grid on; xlabel('Krok (sezon) k'); ylabel('Odlow u_k');
    end
end

function x_next = krok_populacji(x, u, p)
    x1 = x(1);
    x2 = x(2);
    x_next = [x1 + p.r * x1 * (1 - x1 / p.K) - p.a * x1 * x2 - u;
              (1 - p.d) * x2 + p.b * x1 * x2];
end
