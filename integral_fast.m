function val = integral_fast(fun, a, b)

% Schnelle numerische Integration mittels Gauß-Quadratur.
%
% Eingabe:
% fun : Funktionshandle @(x)
% a, b: Integrationsgrenzen
%
% Ausgabe:
% val : Wert des Integrals

% Gauß-Punkte (xi) und Gewichte (w) auf dem Referenzintervall [-1, 1]
% 3 Punkte sind exakt für Polynome bis Grad 2*3 - 1 = 5.

% Wurzel aus 0.6
sqrt3_5 = 0.774596669241483; 

xi_ref = [0; -sqrt3_5; sqrt3_5];
w_ref  = [0.888888888888889; 0.555555555555556; 0.555555555555556]; % [8/9, 5/9, 5/9]

% Transformation vom physikalischen Intervall [a, b] auf [-1, 1]
% x = mid + half_width * xi

mid = 0.5 * (a + b);
hw  = 0.5 * (b - a); % Half-width

% Punkte im physikalischen Raum
x_mapped = mid + hw * xi_ref;

% Funktionsauswertung (vektorisiert)
f_vals = fun(x_mapped);

% Skalarprodukt für das Integral: sum(w_i * f(x_i)) * dx/dxi
% dx/dxi ist 'hw'
val = hw * (w_ref' * f_vals);
end