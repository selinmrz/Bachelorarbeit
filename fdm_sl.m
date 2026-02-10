function [x, y, info] = fdm_sl(prob, params)

% Löst das lineare Sturm-Liouville-Problem RWP mit FDM.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: x - Werte, y - Numerische Lösung, info-Struktur

tic;

% Daten entpacken
N = params.N;
t_span = prob.t_span;
alpha = prob.bv(1);
beta = prob.bv(2);
f = prob.f_fdm;
r = prob.r;
q = prob.q;
p = prob.p;

% Gitterpunkte erzeugen
x = linspace(t_span(1), t_span(2), N+2)';
h = (t_span(2) - t_span(1)) / (N+1);

% Vektoren für innere Punkte definieren
t_inner = x(2:end-1); 

% Vektorisierte Auswertung der Funktionen

% Konstanten vorberechnen
h2_inv = 1 / h^2;
h2_inv_half = 1 / (2*h);

% Staggered Grid für Ableitungen
t_mid = x(1:end-1) + h/2; 
p_mid = p(t_mid);    

% p_minus entspricht p_mid(1:N)
% p_plus  entspricht p_mid(2:N+1)
pm = p_mid(1:N);
pp = p_mid(2:end);

% q, r, f an den inneren Punkten auswerten
qv = q(t_inner);
rv = r(t_inner);
rhs = f(t_inner);

% Assemblierung der Diagonalen (Vektoroperationen) 

% Hauptdiagonale
a = (pp + pm) * h2_inv + rv;

% Untere Nebendiagonale (lower)
b = -pm * h2_inv - qv * h2_inv_half;

% Obere Nebendiagonale (upper)
c = qv * h2_inv_half - pp * h2_inv;

% Randbedingungen einarbeiten

% Linker Rand: Der Term b(1)*y(0) (also b(1)*alpha) wandert auf die rechte Seite
rhs(1) = rhs(1) - b(1) * alpha;

% Rechter Rand: Der Term c(N)*y(N+1) (also c(N)*beta) wandert auf die rechte Seite
rhs(N) = rhs(N) - c(N) * beta;

% Lösen

% Matrix erstellen
A = spdiags([b, a, c], -1:1, N, N);

% System lösen
u_inner = A \ rhs;

% Ergebnis zusammensetzen
y = [alpha; u_inner; beta];

% Info
info.iter = 1; 
info.time = toc;
    
end