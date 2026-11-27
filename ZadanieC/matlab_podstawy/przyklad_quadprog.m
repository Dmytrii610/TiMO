function [x, fval, exitflag] = przyklad_quadprog()
% PRZYKLAD_QUADPROG Minimalistyczny przyklad programowania kwadratowego (quadprog).
%
% Problem:
%   min  0.5 * x'*H*x + f'*x  =  x1^2 + x2^2 - 4*x1 - 6*x2
%   p.o. x1 + x2 <= 3
%        x1, x2 >= 0

    H  = [2, 0;
          0, 2];
    f  = [-4; -6];
    A  = [1, 1];
    b  = 3;
    lb = [0; 0];

    opts = optimoptions('quadprog', 'Display', 'off');
    [x, fval, exitflag] = quadprog(H, f, A, b, [], [], lb, [], [], opts);

    fprintf('[quadprog] x* = [%.4f, %.4f], fval = %.4f, exitflag = %d\n', ...
        x(1), x(2), fval, exitflag);
end
