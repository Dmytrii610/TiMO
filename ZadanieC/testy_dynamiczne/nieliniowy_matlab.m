function wynik = nieliniowy_matlab(N, rysuj)
% NIELINIOWY_MATLAB Sterowanie dyskretnym ukladem drapieznik-ofiara w MATLAB (fmincon).
%
% Uklad nieliniowy dyskretny z natury (krok k = kolejny sezon/pokolenie):
%   x_k = [x1_k; x2_k]  (x1 - populacja ofiar, x2 - populacja drapieznikow)
%   u_k                 (kontrolowany odlow ofiar w sezonie k)
%
% Rownania roznicowe:
%   x1_{k+1} = x1_k + 0.6*x1_k*(1 - x1_k/10) - 0.15*x1_k*x2_k - u_k
%   x2_{k+1} = 0.75*x2_k + 0.05*x1_k*x2_k
%
% Zadanie (Direct Multiple Shooting -> NLP):
%   min  sum_{k=0}^{N-1} (10*(x1_k - 5)^2 + 20*(x2_k - 1.5)^2 + 2*u_k^2)
%        + 100*(x1_N - 5)^2 + 200*(x2_N - 1.5)^2
%   p.o. x_0 = [8.0; 0.8],  rownania roznicowe dla k = 0..N-1
%        x1_k >= 0.5,  x2_k >= 0.2,  0 <= u_k <= 1.5
%
% Uzycie:
%   wynik = nieliniowy_matlab()          % domyslnie N = 60, rysuj = (nargout == 0)
%   wynik = nieliniowy_matlab(80, true)

    if nargin < 1 || isempty(N),     N = 60; end
    if nargin < 2 || isempty(rysuj), rysuj = (nargout == 0); end

    % Parametry modelu drapieznik-ofiara
    p.r   = 0.6;
    p.K   = 10.0;
    p.a   = 0.15;
    p.d   = 0.25;
    p.b   = 0.05;
    x0    = [8.0; 0.8];
    x_ref = [5.0; 1.5];
    nx    = 2;

    t_start = tic;

    % Ograniczenia przedzialowe (x_0 ustalone przez lb = ub = x0)
    lb_X = repmat([0.5; 0.2], N + 1, 1);
    ub_X = repmat([15.0; 10.0], N + 1, 1);
    lb_X(1:nx) = x0;
    ub_X(1:nx) = x0;

    lb_U = zeros(N, 1);
    ub_U = 1.5 * ones(N, 1);

    lb = [lb_X; lb_U];
    ub = [ub_X; ub_U];

    % Punkt startowy (liniowe przejscie od x0 do x_ref)
    X_init = [linspace(x0(1), x_ref(1), N + 1);
              linspace(x0(2), x_ref(2), N + 1)];
    U_init = 0.375 * ones(1, N);
    z0     = [X_init(:); U_init(:)];

    fun_celu = @(z) koszt_populacji(z, N, x_ref);
    fun_ogr  = @(z) ograniczenia_dynamiki(z, N, p);

    opts = optimoptions('fmincon', ...
        'Algorithm',              'interior-point', ...
        'MaxIterations',          500, ...
        'MaxFunctionEvaluations', 2e5, ...
        'Display',                'off');

    czas_budowy = toc(t_start);

    % Rozwiazanie NLP przez fmincon (domyslne roznice skonczone)
    t_solve = tic;
    [z_opt, fval, exitflag, output] = fmincon(fun_celu, z0, [], [], [], [], lb, ub, fun_ogr, opts);
    czas_rozw = toc(t_solve);

    X = reshape(z_opt(1:nx*(N+1)), nx, N + 1);
    U = z_opt(nx*(N+1)+1:end)';

    [~, ceq_end] = ograniczenia_dynamiki(z_opt, N, p);
    blad_dyn = max(abs(ceq_end));

    wynik = struct( ...
        'narzedzie',   'MATLAB fmincon', ...
        'N',           N, ...
        'X',           X, ...
        'U',           U, ...
        'J',           fval, ...
        'czas_budowy', czas_budowy, ...
        'czas_rozw',   czas_rozw, ...
        'czas',        czas_budowy + czas_rozw, ...
        'iter',        output.iterations, ...
        'feval',       output.funcCount, ...
        'exitflag',    exitflag, ...
        'blad_dyn',    blad_dyn);

    fprintf('[Nieliniowy | MATLAB fmincon] N=%d, J=%.4f, iter=%d, feval=%d, czas=%.4f s, blad_dyn=%.2e\n', ...
        N, wynik.J, wynik.iter, wynik.feval, wynik.czas, wynik.blad_dyn);

    if rysuj
        kX = 0:N;
        kU = 0:N-1;
        figure('Name', 'Uklad nieliniowy (drapieznik-ofiara) - MATLAB fmincon');
        subplot(2, 1, 1);
        plot(kX, X(1, :), 'LineWidth', 1.5); hold on;
        plot(kX, X(2, :), '--', 'LineWidth', 1.5);
        yline(x_ref(1), ':b'); yline(x_ref(2), ':r');
        grid on; ylabel('Populacja'); legend('x_1 (ofiary)', 'x_2 (drapiezniki)');
        title(sprintf('Drapieznik-ofiara - MATLAB fmincon (N = %d, J = %.2f, t = %.2f s)', ...
            N, wynik.J, wynik.czas_rozw));

        subplot(2, 1, 2);
        stairs(kU, U, 'LineWidth', 1.5); hold on;
        yline(1.5, ':r'); yline(0, ':k');
        grid on; xlabel('Krok (sezon) k'); ylabel('Odlow u_k');
    end
end

function J = koszt_populacji(z, N, x_ref)
    X = reshape(z(1:2*(N+1)), 2, N + 1);
    U = z(2*(N+1)+1:end);

    x1 = X(1, 1:N);
    x2 = X(2, 1:N);

    J = sum(10 * (x1 - x_ref(1)).^2 + 20 * (x2 - x_ref(2)).^2 + 2 * (U').^2) ...
        + 100 * (X(1, N+1) - x_ref(1))^2 + 200 * (X(2, N+1) - x_ref(2))^2;
end

function [c, ceq] = ograniczenia_dynamiki(z, N, p)
    X = reshape(z(1:2*(N+1)), 2, N + 1);
    U = z(2*(N+1)+1:end);

    c   = [];
    ceq = zeros(2 * N, 1);
    for k = 1:N
        x_next = krok_populacji(X(:, k), U(k), p);
        ceq(2*k-1:2*k) = X(:, k+1) - x_next;
    end
end

function x_next = krok_populacji(x, u, p)
    x1 = x(1);
    x2 = x(2);
    x_next = [x1 + p.r * x1 * (1 - x1 / p.K) - p.a * x1 * x2 - u;
              (1 - p.d) * x2 + p.b * x1 * x2];
end
