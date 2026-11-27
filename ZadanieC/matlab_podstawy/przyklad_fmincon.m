function [x, fval, exitflag] = przyklad_fmincon()
% PRZYKLAD_FMINCON Minimalistyczny przyklad optymalizacji nieliniowej z ograniczeniami (fmincon).
%
% Problem:
%   min  (x1 - 2)^2 + (x2 - 2)^2
%   p.o. x1^2 + x2^2 <= 1
%        x1, x2 >= 0

    f  = @(x) (x(1) - 2)^2 + (x(2) - 2)^2;
    x0 = [0.5; 0.5];
    lb = [0; 0];

    opts = optimoptions('fmincon', 'Display', 'off');
    [x, fval, exitflag] = fmincon(f, x0, [], [], [], [], lb, [], @ograniczenia, opts);

    fprintf('[fmincon] x* = [%.4f, %.4f], fval = %.4f, exitflag = %d\n', ...
        x(1), x(2), fval, exitflag);
end

function [c, ceq] = ograniczenia(x)
    c   = x(1)^2 + x(2)^2 - 1;  % c(x) <= 0
    ceq = [];                   % brak ograniczen rownosciowych
end
