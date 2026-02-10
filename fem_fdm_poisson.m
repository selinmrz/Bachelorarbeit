function [x, y, info] = fem_fdm_poisson(prob, params)

% Löst das Poisson-Problem -u''(x) = f(x) mit FEM und FDM.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: x - Werte, y - Numerische Lösung, info-Struktur

tic;

% Parameter und Gitter
N = params.N;
t_span = prob.t_span;
y_a = prob.bv(1);
y_b = prob.bv(2);
f_fun = prob.f;

% Gitterpunkte 
x = linspace(t_span(1), t_span(2), N+2)';
h = (t_span(2) - t_span(1)) / (N+1);

% Behandlung inhomogener Randbedingungen (Lifting)

% Lineare Funktion für die Randwerte
g = @(t) y_a + (y_b - y_a) * (t - t_span(1)) / (t_span(2) - t_span(1));
g_vec = g(x); % Ausgewertet auf dem Gitter

% Matrix Assemblierung (Steifigkeitsmatrix) 
e = ones(N, 1);
A = 1/h * spdiags([-e, 2*e, -e], -1:1, N, N);

% FEM Lösung
% Berechnung der rechten Seite durch Integration
rhs_FEM = zeros(N, 1);

% Schleife über innere Knoten
for i = 1:N
    xi = x(i+1);     % Aktueller Knoten x_i
    x_prev = x(i);   % Knoten davor x_{i-1}
    x_next = x(i+2); % Knoten danach x_{i+1}
    
    int1 = integral(@(t) f_fun(t) .* (t - x_prev), x_prev, xi);
    
    int2 = integral(@(t) f_fun(t) .* (x_next - t), xi, x_next);
    
    rhs_FEM(i) = (int1 + int2) / h;
end

% Lösen des LGS für innere Punkte (homogenes Problem)
u_fem_inner = A \ rhs_FEM;

% Gesamtlösung zusammensetzen (Ränder + Innere + Lifting)
uh_fem = [0; u_fem_inner; 0] + g_vec;

% FDM Lösung
rhs_FDM = f_fun(x(2:end-1));

u_fdm_inner = A \ (h * rhs_FDM);

% Gesamtlösung zusammensetzen
uh_fdm = [0; u_fdm_inner; 0] + g_vec;

% 6. Ausgabe
y = [uh_fem, uh_fdm]; % Spalte 1: FEM, Spalte 2: FDM

info.time = toc;
end