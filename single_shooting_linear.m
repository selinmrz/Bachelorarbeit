function [t, y, info] = single_shooting_linear(prob, params)

% Löst das RWP für lineare RWP mit der Single Shooting Methode.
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
opts = params.opts;
solver_name = params.solver;

switch solver_name
    case 'ode15s'
        ode_solver = @ode15s;
    otherwise
        ode_solver = @ode45; 
end

% System erster Ordnung
f_shoot = @(t,y) [y(2); f(t,y(1),y(2))];

% Löse AWP mit Startsteigung s = 0
[t, Y0] = ode_solver(f_shoot, t_span, [alpha; 0], opts);
y_end_0 = Y0(end, 1);

% Löse AWP mit Startsteigung s = 1
[~, Y1] = ode_solver(f_shoot, t, [alpha; 1], opts);
y_end_1 = Y1(end, 1);

% Berechnung der optimalen Steigung s 
dS = y_end_1 - y_end_0;
if abs(dS) < eps
    error('Problem ist singulär oder unlösbar mit Single Shooting (Division durch 0).');
end
s = (beta - y_end_0) / dS;

% Zusammensetzen der finalen Lösung
y = Y0 + s * (Y1 - Y0);
y = y(:,1);

info.iter = 1;
info.s = s;
info.time = toc;
end
