function wynik = liniowy_matlab(N, rysuj)
% LINIOWY_MATLAB Sterowanie optymalne dyskretnym ukladem liniowym w MATLAB (quadprog).
%
% Uklad: dyskretny oscylator tlumiony (masa-sprezyna-tlumik), Ts = 0.1 s:
%   x_{k+1} = A * x_k + B * u_k,   x_k = [p_k; v_k]
%   A = [1, 0.1; -0.1, 0.98],      B = [0; 0.1]
%
% Zadanie (Direct Multiple Shooting -> QP):
%   min  sum_{k=0}^{N-1} (x_k' Q x_k + R u_k^2) + x_N' Qf x_N
%   p.o. x_0 = [2; 0],  x_{k+1} = A x_k + B u_k
%        |v_k| <= 1.5,  |u_k| <= 1.5
%
% Uzycie:
%   wynik = liniowy_matlab()          % domyslnie N = 50, rysuj = (nargout == 0)
%   wynik = liniowy_matlab(100, true)

    if nargin < 1 || isempty(N),     N = 50; end
    if nargin < 2 || isempty(rysuj), rysuj = (nargout == 0); end

    % Parametry modelu i funkcji celu
    Ts = 0.1;
    A  = [1, Ts; -Ts, 1 - 0.2 * Ts];
    B  = [0; Ts];
    x0 = [2.0; 0.0];

    Q  = diag([10, 1]);
    R  = 0.5;
    Qf = diag([50, 10]);

    nx = 2;
    nu = 1;
    nz = nx * (N + 1) + nu * N;

    t_start = tic;

    % Macierz kosztu H (quadprog minimalizuje 0.5*z'*H*z + f'*z)
    bloki_Q = repmat({2 * Q}, 1, N);
    H_X = blkdiag(bloki_Q{:}, 2 * Qf);
    H_U = 2 * R * speye(N);
    H   = blkdiag(sparse(H_X), H_U);
    f   = zeros(nz, 1);

    % Ograniczenia rownosciowe: x_0 = x0 oraz x_{k+1} - A*x_k - B*u_k = 0
    Aeq = spalloc(nx * (N + 1), nz, nx + N * (nx + nx * nx + nx * nu));
    beq = zeros(nx * (N + 1), 1);

    Aeq(1:nx, 1:nx) = eye(nx);
    beq(1:nx)       = x0;

    for k = 1:N
        wiersze = nx * k + (1:nx);
        kol_xk  = nx * (k - 1) + (1:nx);
        kol_xk1 = nx * k + (1:nx);
        kol_uk  = nx * (N + 1) + k;

        Aeq(wiersze, kol_xk1) = eye(nx);
        Aeq(wiersze, kol_xk)  = -A;
        Aeq(wiersze, kol_uk)  = -B;
    end

    % Ograniczenia przedzialowe: |v_k| <= 1.5, |u_k| <= 1.5
    lb_X = repmat([-Inf; -1.5], N + 1, 1);
    ub_X = repmat([ Inf;  1.5], N + 1, 1);
    lb_U = -1.5 * ones(N, 1);
    ub_U =  1.5 * ones(N, 1);

    lb = [lb_X; lb_U];
    ub = [ub_X; ub_U];

    czas_budowy = toc(t_start);

    % Rozwiazanie QP przez quadprog
    opts = optimoptions('quadprog', 'Display', 'off');
    t_solve = tic;
    [z_opt, fval, exitflag, output] = quadprog(H, f, [], [], Aeq, beq, lb, ub, [], opts);
    czas_rozw = toc(t_solve);

    X = reshape(z_opt(1:nx*(N+1)), nx, N + 1);
    U = z_opt(nx*(N+1)+1:end)';

    blad_dyn = max(abs(X(:, 2:end) - (A * X(:, 1:end-1) + B * U)), [], 'all');

    wynik = struct( ...
        'narzedzie',   'MATLAB quadprog', ...
        'N',           N, ...
        'Ts',          Ts, ...
        'X',           X, ...
        'U',           U, ...
        'J',           fval, ...
        'czas_budowy', czas_budowy, ...
        'czas_rozw',   czas_rozw, ...
        'czas',        czas_budowy + czas_rozw, ...
        'iter',        output.iterations, ...
        'exitflag',    exitflag, ...
        'blad_dyn',    blad_dyn);

    fprintf('[Liniowy | MATLAB quadprog] N=%d, J=%.4f, iter=%d, czas=%.4f s (rozw=%.4f s), blad_dyn=%.2e\n', ...
        N, wynik.J, wynik.iter, wynik.czas, wynik.czas_rozw, wynik.blad_dyn);

    if rysuj
        tX = (0:N) * Ts;
        tU = (0:N-1) * Ts;
        figure('Name', 'Uklad liniowy - MATLAB quadprog');
        subplot(2, 1, 1);
        plot(tX, X(1, :), 'LineWidth', 1.5); hold on;
        plot(tX, X(2, :), '--', 'LineWidth', 1.5);
        yline(1.5, ':k'); yline(-1.5, ':k');
        grid on; ylabel('Stan'); legend('p_k (polozenie)', 'v_k (predkosc)');
        title(sprintf('Uklad liniowy - MATLAB quadprog (N = %d, J = %.3f)', N, wynik.J));

        subplot(2, 1, 2);
        stairs(tU, U, 'LineWidth', 1.5); hold on;
        yline(1.5, ':r'); yline(-1.5, ':r');
        grid on; xlabel('Czas [s]'); ylabel('Sterowanie u_k');
    end
end
