function [x_opt, fval] = przyklad_nlpsol()
% PRZYKLAD_NLPSOL Minimalistyczny przyklad NLP niskopoziomowego w CasADi (nlpsol + IPOPT).
%
% Rozwiazuje ten sam problem co matlab_podstawy/przyklad_fmincon.m:
%   min  (x1 - 2)^2 + (x2 - 2)^2
%   p.o. x1^2 + x2^2 <= 1
%        x1, x2 >= 0

    import casadi.*

    x = SX.sym('x', 2);
    f = (x(1) - 2)^2 + (x(2) - 2)^2;
    g = x(1)^2 + x(2)^2;

    nlp = struct('x', x, 'f', f, 'g', g);
    opts = struct('ipopt', struct('print_level', 0), 'print_time', false);
    solver = nlpsol('solver', 'ipopt', nlp, opts);

    res   = solver('x0', [0.5; 0.5], 'lbx', [0; 0], 'ubg', 1);
    x_opt = full(res.x);
    fval  = full(res.f);

    fprintf('[CasADi nlpsol] x* = [%.4f, %.4f], fval = %.4f\n', ...
        x_opt(1), x_opt(2), fval);
end
