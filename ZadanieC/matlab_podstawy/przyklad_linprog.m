function [x, fval, exitflag] = przyklad_linprog()
% PRZYKLAD_LINPROG Minimalistyczny przyklad programowania liniowego (linprog).
%
% Problem:
%   min  -2*x1 - 3*x2
%   p.o.  x1 + x2 <= 4
%        2*x1 + x2 <= 5
%         x1, x2 >= 0

    f  = [-2; -3];
    A  = [1, 1;
          2, 1];
    b  = [4; 5];
    lb = [0; 0];

    opts = optimoptions('linprog', 'Display', 'off');
    [x, fval, exitflag] = linprog(f, A, b, [], [], lb, [], opts);

    fprintf('[linprog] x* = [%.4f, %.4f], fval = %.4f, exitflag = %d\n', ...
        x(1), x(2), fval, exitflag);
end
