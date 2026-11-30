function wynik = liniowy_casadi(N, rysuj)
% LINIOWY_CASADI Sterowanie optymalne dyskretnym ukladem liniowym w CasADi (qpsol + qrqp).
%
% Rozwiazuje dokladnie ten sam problem co liniowy_matlab.m:
%   x_{k+1} = A * x_k + B * u_k,   x_k = [p_k; v_k],  Ts = 0.1 s
%   min  sum_{k=0}^{N-1} (x_k' Q x_k + R u_k^2) + x_N' Qf x_N
%   p.o. x_0 = [2; 0],  |v_k| <= 1.5,  |u_k| <= 1.5
%
% Uzycie:
%   wynik = liniowy_casadi()          % domyslnie N = 50, rysuj = (nargout == 0)
%   wynik = liniowy_casadi(100, true)

    import casadi.*

    if nargin < 1 || isempty(N),     N = 50; end
    if nargin < 2 || isempty(rysuj), rysuj = (nargout == 0); end

    % Parametry modelu i funkcji celu (identyczne z liniowy_matlab.m)
    Ts = 0.1;
    A  = [1, Ts; -Ts, 1 - 0.2 * Ts];
    B  = [0; Ts];
    x0 = [2.0; 0.0];

    Q  = diag([10, 1]);
    R  = 0.5;
    Qf = diag([50, 10]);

    nx = 2;

    t_start = tic;

    % Zmienne symboliczne (Direct Multiple Shooting)
    X_sym = SX.sym('X', nx, N + 1);
    U_sym = SX.sym('U', 1, N);

    % Funkcja celu i ograniczenia dynamiki
    J_sym = 0;
    g_list = cell(N + 1, 1);
    g_list{1} = X_sym(:, 1) - x0;

    for k = 1:N
        xk = X_sym(:, k);
        uk = U_sym(:, k);
        J_sym = J_sym + xk' * Q * xk + R * uk^2;
        g_list{k + 1} = X_sym(:, k + 1) - (A * xk + B * uk);
    end
    xN = X_sym(:, N + 1);
    J_sym = J_sym + xN' * Qf * xN;

    z_sym = [X_sym(:); U_sym(:)];
    g_sym = vertcat(g_list{:});

    qp   = struct('x', z_sym, 'f', J_sym, 'g', g_sym);
    opts = struct('print_time', false, 'print_iter', false, 'print_header', false);
    solver = qpsol('solver', 'qrqp', qp, opts);

    % Ograniczenia przedzialowe i rownosciowe
    lb_X = repmat([-inf; -1.5], N + 1, 1);
    ub_X = repmat([ inf;  1.5], N + 1, 1);
    lb_U = -1.5 * ones(N, 1);
    ub_U =  1.5 * ones(N, 1);

    lbx = [lb_X; lb_U];
    ubx = [ub_X; ub_U];
    lbg = zeros(nx * (N + 1), 1);
    ubg = zeros(nx * (N + 1), 1);

    czas_budowy = toc(t_start);

    % Rozwiazanie QP
    t_solve = tic;
    res = solver('lbx', lbx, 'ubx', ubx, 'lbg', lbg, 'ubg', ubg);
    czas_rozw = toc(t_solve);

    z_opt = full(res.x);
    X = reshape(z_opt(1:nx*(N+1)), nx, N + 1);
    U = z_opt(nx*(N+1)+1:end)';
    fval = full(res.f);

    stats = solver.stats();
    if isfield(stats, 'iter_count')
        iter = stats.iter_count;
    else
        iter = NaN;
    end

    blad_dyn = max(abs(X(:, 2:end) - (A * X(:, 1:end-1) + B * U)), [], 'all');

    wynik = struct( ...
        'narzedzie',   'CasADi qpsol (qrqp)', ...
        'N',           N, ...
        'Ts',          Ts, ...
        'X',           X, ...
        'U',           U, ...
        'J',           fval, ...
        'czas_budowy', czas_budowy, ...
        'czas_rozw',   czas_rozw, ...
        'czas',        czas_budowy + czas_rozw, ...
        'iter',        iter, ...
        'status',      stats.return_status, ...
        'blad_dyn',    blad_dyn);

    fprintf('[Liniowy | CasADi qrqp] N=%d, J=%.4f, iter=%g, czas=%.4f s (rozw=%.4f s), blad_dyn=%.2e\n', ...
        N, wynik.J, wynik.iter, wynik.czas, wynik.czas_rozw, wynik.blad_dyn);

    if rysuj
        tX = (0:N) * Ts;
        tU = (0:N-1) * Ts;
        figure('Name', 'Uklad liniowy - CasADi qpsol');
        subplot(2, 1, 1);
        plot(tX, X(1, :), 'LineWidth', 1.5); hold on;
        plot(tX, X(2, :), '--', 'LineWidth', 1.5);
        yline(1.5, ':k'); yline(-1.5, ':k');
        grid on; ylabel('Stan'); legend('p_k (polozenie)', 'v_k (predkosc)');
        title(sprintf('Uklad liniowy - CasADi qrqp (N = %d, J = %.3f)', N, wynik.J));

        subplot(2, 1, 2);
        stairs(tU, U, 'LineWidth', 1.5); hold on;
        yline(1.5, ':r'); yline(-1.5, ':r');
        grid on; xlabel('Czas [s]'); ylabel('Sterowanie u_k');
    end
end
