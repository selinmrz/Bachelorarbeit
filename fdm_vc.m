function [x, y, info] = fdm_vc(prob, params)

% Löst das lineare variable Koeffizienten RWP mit FDM.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: x - Werte, y - Numerische Lösung, info-Struktur

tic;

% Daten entpacken
N = params.N;
t_span = prob.t_span;
f = prob.f_fdm;
r = prob.r;
p = prob.p;

% Gitter erzeugen
% x enthält alle Punkte: Rand links, N innere, Rand rechts
x = linspace(t_span(1), t_span(2), N+2)';
h = (t_span(2) - t_span(1)) / (N+1);

% Vektoren definieren
% Innere Punkte x_j (für j=1..N)
x_inner = x(2:end-1);

% Staggered Grid x_{j+1/2}
% Es gibt N+1 Intervalle zwischen den N+2 Punkten.
x_mid = x(1:end-1) + h/2; 

% Auswertung der Koeffizienten (Vektorisierung) ---
p_vals = p(x_mid);
r_vals = r(x_inner);
f_vals = f(x_inner);

% Hilfsvariable für 1/h^2
h2_inv = 1 / h^2;

% Matrix-Assemblierung (A_h = D_h + R_h) ---

% Wir benötigen Vektoren für die Diagonalen der Matrix A (Größe N x N)

% Lower Diagonal (Nebendiagonale unten):
lower = -p_vals(1:end-1) * h2_inv;

% Upper Diagonal (Nebendiagonale oben):
upper = -p_vals(2:end) * h2_inv;

% Main Diagonal (Hauptdiagonale):
main_D = (p_vals(1:end-1) + p_vals(2:end)) * h2_inv;
main  = main_D + r_vals;

% Rechte Seite initialisieren
rhs = f_vals;

% Randbedingungen einarbeiten

% Linker Rand (j=1):
rhs(1) = rhs(1) + (p_vals(1) * h2_inv) * d0;

% Rechter Rand (j=N):
rhs(N) = rhs(N) + (p_vals(end) * h2_inv) * d1;

% Lösen

% Matrix A erstellen 
A = spdiags([lower, main, upper], -1:1, N, N);

% LGS lösen
u_inner = A \ rhs;

% Ergebnis zusammensetzen ---
y = [d0; u_inner; d1];

% Info
info.iter = 1;
info.time = toc;
    
end