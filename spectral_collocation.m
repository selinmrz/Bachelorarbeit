function [x, y, info] = spectral_collocation(prob, params)

% Löst RWP u''(x) = f(x) mittels Kollokation 
%
% Eingabe: problem- und param-Struktur
% Ausgabe: x - Werte, y - Numerische Lösung, info-Struktur

tic;

% Diskretisierung und Parameter
m = params.N - 1; 

a = prob.t_span(1);
b = prob.t_span(2);
ya = prob.bv(1);
yb = prob.bv(2);

% Gauß-Lobatto Punkte auf [-1, 1] 
k = (0:m)';
xi = -cos(pi * k / m);

% Transformation auf das physikalische Intervall [a, b]
x = (b - a)/2 * xi + (a + b)/2;

% Aufbau der Differentiationsmatrix D_m
D = zeros(m+1, m+1);

% Gewichte c 
d = ones(m+1, 1);
d(1) = 2; 
d(end) = 2;

% Matrix füllen
for j = 0:m
    for k = 0:m
        row = k + 1; % Matlab Index
        col = j + 1; % Matlab Index
        
        if k ~= j
            % Nebeneinträge
            numerator = d(row) / d(col) * (-1)^(k + j);
            denominator = xi(row) - xi(col);
            D(row, col) = numerator / denominator;
            
        else
            % Diagonaleinträge
            if k == 0
                D(row, col) = -(2*m^2 + 1) / 6;
            elseif k == m
                D(row, col) = (2*m^2 + 1) / 6;
            else
                D(row, col) = -xi(row) / (2 * (1 - xi(row)^2));
            end
        end
    end
end

% Quadrat der Differentiationsmatrix für die zweite Ableitung
D2 = D^2;

% Skalierung vom Referenzintervall [-1, 1] auf [a, b]
scaling_factor = (2 / (b - a))^2;
D2_phys = D2 * scaling_factor;

A = -D2_phys;

% Einarbeiten der Randbedingungen 
f = prob.f_sc(x);

% Indizes für innere Punkte (
idx_inner = 2:m;

% Systemmatrix für innere Punkte
A_inner = A(idx_inner, idx_inner);

% Rechte Seite anpassen 
rhs_inner = f(idx_inner);

% Einfluss vom linken Rand (Index 1)
rhs_inner = rhs_inner - A(idx_inner, 1) * ya;

% Einfluss vom rechten Rand (Index m+1)
rhs_inner = rhs_inner - A(idx_inner, m+1) * yb;

% Lösen des linearen Gleichungssystems
u_inner = A_inner \ rhs_inner;

% Ergebnis zusammensetzen
y = [ya; u_inner; yb];

info.time = toc;
end