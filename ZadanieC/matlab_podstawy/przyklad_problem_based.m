function [x, fval, exitflag] = przyklad_problem_based()
% PRZYKLAD_PROBLEM_BASED Minimalistyczny przyklad podejscia problem-based (optimproblem).
%
% Rozwiazuje ten sam problem co przyklad_fmincon, ale w zapisie deklaratywnym:
%   min  (x1 - 2)^2 + (x2 - 2)^2
%   p.o. x1^2 + x2^2 <= 1
%        x1, x2 >= 0

    prob = optimproblem('ObjectiveSense', 'minimize');
    xv   = optimvar('x', 2, 'LowerBound', 0);

    prob.Objective        = (xv(1) - 2)^2 + (xv(2) - 2)^2;
    prob.Constraints.kolo = xv(1)^2 + xv(2)^2 <= 1;

    x0.x = [0.5; 0.5];
    opts = optimoptions('fmincon', 'Display', 'off');
    [sol, fval, exitflag] = solve(prob, x0, 'Options', opts);
    x = sol.x;

    fprintf('[problem-based] x* = [%.4f, %.4f], fval = %.4f, exitflag = %d\n', ...
        x(1), x(2), fval, exitflag);
end
