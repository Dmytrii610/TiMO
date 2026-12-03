function [x, fval, exitflag] = przyklad_fminunc()
% PRZYKLAD_FMINUNC Minimalistyczny przyklad optymalizacji nieliniowej bez ograniczen (fminunc).
%
% Problem (funkcja Rosenbrocka):
%   min  (1 - x1)^2 + 100*(x2 - x1^2)^2

    f  = @(x) (1 - x(1))^2 + 100*(x(2) - x(1)^2)^2;
    x0 = [-1.2; 1.0];

    opts = optimoptions('fminunc', 'Display', 'off');
    [x, fval, exitflag] = fminunc(f, x0, opts);

    fprintf('[fminunc] x* = [%.4f, %.4f], fval = %.6f, exitflag = %d\n', ...
        x(1), x(2), fval, exitflag);
end
