function [t, y, info] = single_shooting_newton_fd(prob, params)

% Löst das RWP mit der Single Shooting Methode mit dem Newton
% Verfahren. Dabei werden die Ableitungen durch numerische Differentation
% bestimmt.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: t - Zeiten, y - Numerische Lösung, info-Struktur

tic;

% Entpacken der problem Daten
t_span = prob.t_span;
bv = prob.bv;
f = prob.f;
a = t_span(1);
b = t_span(2);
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

% in System 1. Ordnung umwandeln
ode_sys = @(t, Y) [Y(2); f(t, Y(1), Y(2))];

% Initialisieren für Abbruchkriterium
dS = 0;

% Newton Methode mit numerischer Differentiation
for iter = 1:maxIt

    [t, Y_sol] = ode_solver(ode_sys, [a, b], [alpha; s(end)], opts);
    y_end = Y_sol(end, 1);
    
    % Residuum F(s)
    F = y_end - beta;
    
    % Abbruchkriterium
    if abs(F) <= tol && abs(dS) <= tol
        break;
    end
   
    % Bestimmung optimales delta
    if abs(s(end)) < eps
        delta = sqrt(eps);
    else
        delta = sqrt(eps) * abs(s(end));
    end

    [~, Y_delta] = ode_solver(ode_sys, [a, b], [alpha; s(end) + delta], opts);
    y_end_delta = Y_delta(end, 1);
    
    % numerische Annäherung an Ableitung F'(s)
    J = (y_end_delta - y_end) / delta;
    
    if abs(J) < eps
        warning('Ableitung 0: Newton abgebrochen.');
        break;
    end
    
    % Newton Schritt
    dS = - F/J;
    s = [s; s(end) + dS];

end

y = Y_sol(:,1);
info.iter = iter;
info.time = toc;
info.s = s;

end