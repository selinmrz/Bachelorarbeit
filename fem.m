function [x, u, info] = fem(prob, params)

% Löst das lineare RWP mittels Finite-Elemente-Methode.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: x - Werte, y - Numerische Lösung, info-Struktur

tic;

degree = params.fem;
N_elements = params.N;

% Anzahl der globalen Knoten berechnen

N_nodes = N_elements * degree + 1;

% Gittererzeugung ---
a = prob.t_span(1);
b = prob.t_span(2);

% Globaler Vektor der Knoten
x = linspace(a, b, N_nodes)';

% Element-Länge (physikalisch)
h_element = (b - a) / N_elements;

% Definition der Formfunktionen auf Referenz [0, 1]
if degree == 1
    % Linear (2 Knoten pro Element)
    phi  = {@(xi) 1 - xi, @(xi) xi};
    dphi = {@(xi) -1 + 0*xi, @(xi) 1 + 0*xi};
elseif degree == 2
    % Quadratisch (3 Knoten pro Element)
    phi = { ...
        @(xi) (1 - xi) .* (1 - 2*xi), ... % Links
        @(xi) 4 * xi .* (1 - xi), ...     % Mitte
        @(xi) xi .* (2*xi - 1) };         % Rechts
    dphi = { ...
        @(xi) -3 + 4*xi, ...              % Ableitung Links
        @(xi) 4 - 8*xi, ...               % Ableitung Mitte
        @(xi) -1 + 4*xi };                % Ableitung Rechts
else
    error('FEM: Nur Grad 1 oder 2 unterstuetzt.');
end

nodes_per_elem = degree + 1;

% Assemblierung ---
% Pre-Allocation der Sparse-Matrix
A = spalloc(N_nodes, N_nodes, N_nodes * (2*degree+1));
rhs = zeros(N_nodes, 1);

% Schleife über alle Elemente
for k = 1:N_elements
    % Bestimmung der globalen Indizes für dieses Element
    % Formel: Startindex = (ElementNr - 1) * Grad + 1
    idx_start = (k-1) * degree + 1;
    idx_local = idx_start : (idx_start + degree);
    
    % Koordinate des linken Rands des aktuellen Elements
    x_k_left = x(idx_start);
    
    % Abbildungsfunktion: Referenz [0,1] -> Physikalisch [x_k, x_k+1]
    map_x = @(xi) x_k_left + xi * h_element;
    
    % Lokale Matrizen
    A_loc = zeros(nodes_per_elem, nodes_per_elem);
    rhs_loc = zeros(nodes_per_elem, 1);
    
    % Doppelschleife über lokale Basisfunktionen
    for i = 1:nodes_per_elem       % Testfunktion v
        for j = 1:nodes_per_elem   % Ansatzfunktion u
            
            % Integrand auf dem Referenzelement zusammenbauen
            % Transformationsregel: dx = h * dxi, d/dx = (1/h) * d/dxi
            
            integrand_A = @(xi) ...
                (1/h_element) * prob.p(map_x(xi)) .* dphi{j}(xi) .* dphi{i}(xi) + ... % Diffusion
                (1)           * prob.q(map_x(xi))  .* dphi{j}(xi) .* phi{i}(xi)  + ... % Konvektion
                (h_element)   * prob.gamma(map_x(xi)) .* phi{j}(xi)  .* phi{i}(xi);       % Reaktion
            
            % Integration durchführen
            if params.exact_integration
                A_loc(i,j) = integral(integrand_A, 0, 1, 'ArrayValued', true);
            else
                A_loc(i,j) = integral_fast(integrand_A, 0, 1);
            end
        end
        
        % Rechte Seite 
        integrand_rhs = @(xi) prob.f(map_x(xi)) .* phi{i}(xi) * h_element;
        
        if params.exact_integration
            rhs_loc(i) = integral(integrand_rhs, 0, 1, 'ArrayValued', true);
        else
            rhs_loc(i) = integral_fast(integrand_rhs, 0, 1);
        end
    end
    
    % In globale Struktur einsortieren (Addieren)
    A(idx_local, idx_local) = A(idx_local, idx_local) + A_loc;
    rhs(idx_local) = rhs(idx_local) + rhs_loc;
end

% Randbedingungen 
ua = prob.bv(1);
ub = prob.bv(2);

% Linker Rand (Index 1)
A(1, :) = 0; 
A(1, 1) = 1; 
rhs(1) = ua;

% Rechter Rand (Letzter Index)
A(end, :) = 0; 
A(end, end) = 1; 
rhs(end) = ub;

% Lösen
u = A \ rhs;

% Info füllen
info.time = toc;
info.N_nodes = N_nodes;
end