function [x_opt, fval] = przyklad_qpsol()
% PRZYKLAD_QPSOL Minimalistyczny przyklad programowania kwadratowego w CasADi (qpsol).
%
% Rozwiazuje ten sam problem co matlab_podstawy/przyklad_quadprog.m:
%   min  x1^2 + x2^2 - 4*x1 - 6*x2
%   p.o. x1 + x2 <= 3
%        x1, x2 >= 0

    import casadi.*

    x = SX.sym('x', 2);
    f = x(1)^2 + x(2)^2 - 4*x(1) - 6*x(2);
    g = x(1) + x(2);

    qp = struct('x', x, 'f', f, 'g', g);
    opts = struct('print_time', false);
    solver = qpsol('solver', 'qrqp', qp, opts);

    res   = solver('lbx', [0; 0], 'ubg', 3);
    x_opt = full(res.x);
    fval  = full(res.f);

    fprintf('[CasADi qpsol] x* = [%.4f, %.4f], fval = %.4f\n', ...
        x_opt(1), x_opt(2), fval);
end
