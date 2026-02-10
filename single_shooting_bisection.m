function [t, y, info] = single_shooting_bisection(prob, params)

% Löst das RWP mit der Single Shooting Methode mit dem Bisektions-Verfahren
%
% Eingabe: problem- und param-Struktur
% Ausgabe: t - Zeiten, y - Numerische Lösung, info-Struktur

tic;

% Entpacken der problem Daten
t_span = prob.t_span;
bv = prob.bv;
f = prob.f;
beta = bv(2);

% Entpacken der param Daten
tol = params.tol;
maxIt = params.maxIt;
opts = params.opts;
solver_name = params.solver;
s0 = params.s0;
s1 = params.s1;
s = [s0; s1];

switch solver_name
    case 'ode15s'
        ode_solver = @ode15s;
    otherwise
        ode_solver = @ode45; 
end

% Lösen der AWP
[~, y_s0] = ode_solver(f, t_span, [0; s0]);
[~, y_s1] = ode_solver(f, t_span, [0; s1]);

% Auswertung F(s) = y(b; s) - beta
F1 = y_s0(end,1) - beta;
F2 = y_s1(end,1) - beta;

if F1 * F2 > 0
    fprintf('Keine Nustelle im Intervall: Wähle andere Startwerte\n');
    t = NaN;
    y = NaN;
    info.iter = 0;
    info.s = NaN;
    info.time = toc;
    return
end

for i = 1:maxIt

    % Berechne Mitte des Intervalls
    mid = (s0 + s1) / 2;
    [t_mid, y_mid] = ode_solver(f, t_span, [0; mid], opts);
    F_mid = y_mid(end,1) - beta;

    % Iterierten speichern
    s = [s; mid];

    % Abbruchkriterium
    if abs(F_mid) < tol || abs(s1 - s0) <= tol
        break;
    end

    % Bisektionsschritt
    if F1 * F_mid < 0
        s1 = mid;
    else
        s0 = mid;
        F1 = F_mid;
    end
end

t = t_mid;
y = y_mid;

info.iter = i;
info.time = toc;
info.s = s;
end
