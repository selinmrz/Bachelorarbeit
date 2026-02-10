function [x, y, info] = spectral_collocation_fft(prob, params)

% Löst RWP u''(x) = f(x) mittels Chebyshev-Spektralmethode via FFT 
%
% Eingabe: problem- und param-Struktur
% Ausgabe: x - Werte, y - Numerische Lösung, info-Struktur

tic;

% Parameter und Gitter 
N = params.N - 1; 
a = prob.t_span(1);
b = prob.t_span(2);
ya = prob.bv(1);
yb = prob.bv(2);

% Chebyshev-Gitter (Gauß-Lobatto Punkte) auf [-1, 1]
k = (0:N)';
xi = cos(pi * k / N); 

% Transformation auf physikalisches Intervall [a, b]
% x = 0.5 * ( (b-a)*xi + (b+a) )
L = b - a;
x = 0.5 * (L * xi + (b + a));

% Rechte Seite auswerten und skalieren
f_val = prob.f_sc(x);
rhs = (L/2)^2 * f_val;

% Spektrale Transformation (Werte -> Koeffizienten)
% Wir nutzen die FFT (entspricht einer diskreten Cosinus-Trafo)
coeffs_f = cheb_vals2coeffs(rhs);

% Lösen der DGL im Spektralraum (Integration)

% Erste Integration: u'
coeffs_du = cheb_integrate(coeffs_f);

% Zweite Integration: u_partikulär 
coeffs_u_part = cheb_integrate(coeffs_du);

% Rücktransformation: Partikuläre Lösung auf dem Gitter
u_part = cheb_coeffs2vals(coeffs_u_part);

% Randbedingungen einarbeiten 

% Werte von u_part an den Rändern 
val_right = u_part(1);   % bei xi = 1  (x = b)
val_left  = u_part(end); % bei xi = -1 (x = a)

rhs_a = ya - val_left;
rhs_b = yb - val_right;

B_const = 0.5 * (rhs_a + rhs_b);
A_slope = 0.5 * (rhs_b - rhs_a);

% Gesamtlösung
y = u_part + A_slope * xi + B_const;

% Aufräumen und Ausgabe
% Da das Chebyshev Gitter oft von 1 bis -1 läuft (wegen cos),
% sortieren wir es für die Ausgabe oft von a nach b.
if x(1) > x(end)
    x = flipud(x);
    y = flipud(y);
end

info.time = toc;
end

% -------------------------------------------------------------------------
% HILFSFUNKTIONEN FÜR FFT-BASIERTE CHEBYSHEV METHODEN
% -------------------------------------------------------------------------

function coeffs = cheb_vals2coeffs(vals)
% Berechnet Chebyshev-Koeffizienten aus Werten an Gauß-Lobatto Punkten
% mittels FFT. O(N log N).
N = length(vals) - 1;

% Erweitere Vektor für FFT (Spiegelung)
v = [vals; flipud(vals(2:N))]; 

% FFT
v_hat = fft(v);

% Koeffizienten extrahieren
coeffs = real(v_hat(1:N+1));

% Skalierung
coeffs = coeffs / N;
coeffs(1) = coeffs(1) / 2;
coeffs(end) = coeffs(end) / 2;
end

function vals = cheb_coeffs2vals(coeffs)
% Berechnet Werte an Gauß-Lobatto Punkten aus Chebyshev-Koeffizienten
% mittels IFFT. O(N log N).
N = length(coeffs) - 1;

% Vektor für IFFT vorbereiten
tmp = coeffs;
tmp(1) = tmp(1) * 2;
tmp(end) = tmp(end) * 2;

v_hat = [tmp; flipud(tmp(2:N))];

% Korrekter Weg via Standard IFFT Definition:
v = ifft(v_hat);

vals = real(v(1:N+1)) * N; 
vals = vals / 2; % Korrekturfaktor
end

function C_int = cheb_integrate(C)
% Integriert eine Chebyshev-Reihe im Koeffizientenraum.
% Wenn f(x) = sum c_k T_k(x), berechnet dies C_int für F, sodass F' = f.
%
% Relation: 2k * C_int(k) = C(k-1) - C(k+1)  (für k>1)
% C_int(1) wird separat berechnet.
% Integrationskonstante (Mode 0) wird hier auf 0 gesetzt.

N = length(C) - 1;
C_int = zeros(N+1, 1);

k = 1:N-1; 

for idx = 3:N
    k_mode = idx - 1;
    C_int(idx) = (C(idx-1) - C(idx+1)) / (2 * k_mode);
end

% Randfall für Mode N (wir nehmen an C(N+2) = 0)
C_int(N+1) = C(N) / (2*N);

% Randfall für Mode 1 (Index 2)
C_int(2) = C(1) - 0.5 * C(3); 

% Integrationskonstante Mode 0 (Index 1) bleibt 0.
end