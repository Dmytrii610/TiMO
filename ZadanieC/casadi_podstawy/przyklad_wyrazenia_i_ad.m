function [f_val, grad_val, hess_val] = przyklad_wyrazenia_i_ad()
% PRZYKLAD_WYRAZENIA_I_AD Minimalistyczny przyklad wyrazen symbolicznych i AD w CasADi.
%
% Buduje symboliczna funkcje f(x) = (x1 - 2)^2 + (x2 - 2)^2, automatycznie
% wyznacza jej dokladny gradient i hesjan, a nastepnie ewaluuje w punkcie x = [1; 3].

    import casadi.*

    x = SX.sym('x', 2);
    f = (x(1) - 2)^2 + (x(2) - 2)^2;

    [H, grad] = hessian(f, x);
    F = Function('F', {x}, {f, grad, H});

    [f_dm, g_dm, H_dm] = F([1; 3]);
    f_val    = full(f_dm);
    grad_val = full(g_dm);
    hess_val = full(H_dm);

    fprintf('[CasADi AD] f([1,3]) = %.4f, grad = [%.4f, %.4f]\n', ...
        f_val, grad_val(1), grad_val(2));
end
