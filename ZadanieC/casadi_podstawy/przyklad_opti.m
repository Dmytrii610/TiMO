function [x_opt, fval] = przyklad_opti()
% PRZYKLAD_OPTI Minimalistyczny przyklad interfejsu wysokopoziomowego Opti w CasADi.
%
% Rozwiazuje ten sam problem co przyklad_nlpsol oraz matlab_podstawy/przyklad_problem_based.m:
%   min  (x1 - 2)^2 + (x2 - 2)^2
%   p.o. x1^2 + x2^2 <= 1
%        x1, x2 >= 0

    import casadi.*

    opti = casadi.Opti();
    x = opti.variable(2, 1);

    opti.minimize((x(1) - 2)^2 + (x(2) - 2)^2);
    opti.subject_to(x(1)^2 + x(2)^2 <= 1);
    opti.subject_to(x >= 0);

    opti.set_initial(x, [0.5; 0.5]);
    opts = struct('ipopt', struct('print_level', 0), 'print_time', false);
    opti.solver('ipopt', opts);

    sol   = opti.solve();
    x_opt = sol.value(x);
    fval  = sol.value(opti.f);

    fprintf('[CasADi Opti] x* = [%.4f, %.4f], fval = %.4f\n', ...
        x_opt(1), x_opt(2), fval);
end
