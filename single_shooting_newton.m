function [t, y, info] = single_shooting_newton(prob, params)

% Löst das RWP mit der Single Shooting Methode mit dem Newton
% Verfahren. 
%
% Eingabe: problem- und param-Struktur
% Ausgabe: t - Zeiten, y - Numerische Lösung, info-Struktur

tic;

% Entpacken der problem Daten
t_span = prob.t_span;
bv = prob.bv;
f = prob.f;
dy = prob.dy;
dyp = prob.dyp;
alpha = bv(1);
beta = bv(2);

% Entpacken der param Daten
tol = params.tol;
maxIt = params.maxIt;
opts = params.opts;
solver_name = params.solver;
s0 = params.s0;
s = s0;

switch solver_name
    case 'ode15s'
        ode_solver = @ode15s;
    otherwise
        ode_solver = @ode45; 
end

for i = 1:maxIt

    % Anfangswerte: x1 = v, x2 = v', x3 = y, x4 = y'
    x0 = [0; 1; alpha; s(end)];

    fN = @(t,x) [ ...
        x(2); ...
        dy(t,x(3),x(4))*x(1) + dyp(t,x(3),x(4))*x(2); ...
        x(4); ...
        f(t,x(3),x(4)) ...
    ];

    [t, y] = ode_solver(fN, t_span, x0, opts);

    % Ableitung F'(s)
    J = y(end,1);

    % Residuum F(s)
    F = y(end,3) - beta;

    if abs(J) < eps
        warning('Ableitung 0: Newton abgebrochen.');
        break;
    end
    dS = -F / J;

    % Newton Schritt
    s = [s; s(end) + dS];
    
    % Abbruchkriterium
    if abs(F) <= tol && abs(dS) <= tol
        iter = i;
        break;
    end
end

y = y(:,3);
info.iter = i;
info.time = toc;
info.s = s;
end
