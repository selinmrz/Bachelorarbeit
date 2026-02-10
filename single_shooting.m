function [t, y, info] = single_shooting(prob, params)

% Löst das RWP mit der Single Shooting Methode mit fzero. 
%
% Eingabe: problem- und param-Struktur
% Ausgabe: t - Zeiten, y - Numerische Lösung, info-Struktur

tic;

% Entpacken der problem Daten
t_span = prob.t_span;
bv = prob.bv;
f = prob.f;
alpha = bv(1);
beta = bv(2);

% Entpacken der param Daten
tol = params.tol;
maxIt = params.maxIt;
opts = params.opts;
solver_name = params.solver;
s0 = params.s0;

s = s0;
options = optimset('TolX', tol, 'MaxIter', maxIt);

switch solver_name
    case 'ode15s'
        ode_solver = @ode15s;
    otherwise
        ode_solver = @ode45; 
end

% System erster Ordnung
f_shoot = @(t,Y) [Y(2); f(t,Y(1),Y(2))];

% Bestimmung von s
[s, ~, ~, output] = fzero(@F_shoot, s0, options);

% Lösen der AWP
[t, y] = ode_solver(f_shoot, t_span, [alpha; s], opts);
y = y(:,1);

% Shooting Funktion F(s)
function Fval = F_shoot(s)
    [~, Y_sol] = ode_solver(f_shoot, t_span, [alpha; s], opts);
    Fval = Y_sol(end,1) - beta;
end

info.iter = output.iterations;
info.time = toc;
end
