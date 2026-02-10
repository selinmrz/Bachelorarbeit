function [t, y, info] = multiple_shooting_newton(prob, params)

% Löst das RWP mit der Multiple Shooting Methode und dem Newton-Verfahren.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: t - Zeiten, y - Numerische Lösung, info-Struktur

tic;

% Entpacken der problem Daten
t_span = prob.t_span;
bv = prob.bv;
f = prob.f;
dy = prob.dy;
dyp = prob.dyp;
alpha = bv(1);
beta = bv(2);

% Entpacken der param Daten
tol = params.tol;
maxIt = params.maxIt;
N = params.N;   
M = N + 1;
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

% Zeitgitter erstellen
T_grid = linspace(t_span(1), t_span(2), M);

% Lösungsvektor initialisieren
Z = zeros(2*M, 1);

% Initialisierung: y linear interpoliert, y' konstant
Z(1:2:end) = linspace(alpha, beta, M);       % y Werte
Z(2:2:end) = s0;    % y' Werte 

% Erweiterte DGL: [y; y'; v11; v21; v12; v22]
% (v_ij sind Einträge der Fundamentalmatrix Phi)
ode_variational = @(t, x) variational_sys(t, x, f, dy, dyp);

iter = 0;
converged = false;

% Newton-Schleife
for k = 1:maxIt
    iter = k;
    
    % Residuum-Vektor F und Sparse-Matrix-Triplets initialisieren
    F = zeros(2*M, 1);
    
    % Wir sammeln Indizes für die sparse Jacobi-Matrix J
    % Schätzung der Anzahl der Non-Zeros: 
    % - Randbedingungen: 2 Elemente
    % - Kontinuität: N Intervalle * (2 Zeilen) * (2 Startvars + 2 Endvars) = 8*N
    nz_max = 2 + 8*N;
    I_idx = zeros(nz_max, 1);
    J_idx = zeros(nz_max, 1);
    V_val = zeros(nz_max, 1);
    idx_counter = 0;
    
    %Randbedingungen (Erste und Letzte Zeile im Gleichungssystem) ---
    
    % 1. Linker Rand: y(1) - alpha = 0
    % Index im Vektor Z: 1 (entspricht y_1)
    row_idx = 1;
    F(row_idx) = Z(1) - alpha;
    
    % Ableitung nach Z(1) ist 1
    idx_counter = idx_counter + 1;
    I_idx(idx_counter) = row_idx; J_idx(idx_counter) = 1; V_val(idx_counter) = 1;
    
    % 2. Rechter Rand: y(M) - beta = 0
    % Index im Vektor Z: 2*M-1 (entspricht y_M)
    row_idx = 2*M;
    F(row_idx) = Z(2*M - 1) - beta;
    
    % Ableitung nach Z(2*M-1) ist 1
    idx_counter = idx_counter + 1;
    I_idx(idx_counter) = row_idx; J_idx(idx_counter) = 2*M - 1; V_val(idx_counter) = 1;
    
    % Speichern der Trajektorien für den finalen Output
    t_full = [];
    y_full = [];
    
    % Schleife über alle Intervalle (Shooting) ---
    for i = 1:N
        % Indizes im Zustandsvektor Z für Intervall i (Start) und i+1 (Ziel)
        idx_start = 2*(i-1) + 1; % Z Indizes für [y_i, yp_i]
        idx_end   = 2*i + 1;     % Z Indizes für [y_{i+1}, yp_{i+1}]
        
        % Aktuelle Startwerte am Knoten i
        y0_val  = Z(idx_start);
        yp0_val = Z(idx_start + 1);
        
        % Startvektor für ODE: [y; y'; 1; 0; 0; 1] 
        init_aug = [y0_val; yp0_val; 1; 0; 0; 1];
        
        % Integration über das Intervall [t_i, t_{i+1}]
        t_int = [T_grid(i), T_grid(i+1)];
        [t_sol, x_sol] = ode_solver(ode_variational, t_int, init_aug, opts);
        
        % Endwerte am Knoten i+1 extrahieren
        x_final = x_sol(end, :)';
        y_end   = x_final(1);
        yp_end  = x_final(2);
        
        % Fundamentalmatrix G_i = d(Phi)/d(x_i) am Ende des Intervalls
        % G = [v11, v12; v21, v22]
        G = [x_final(3), x_final(5); 
             x_final(4), x_final(6)];
         
        % Residuum füllen
        % Gleichung: Phi(t_{i+1}; x_i) - x_{i+1} = 0
        % Zeilen im globalen System F: 2*i und 2*i+1
        row_y  = 2*i;     
        row_yp = 2*i + 1;
        
        F(row_y)  = y_end  - Z(idx_end);
        F(row_yp) = yp_end - Z(idx_end+1);
        
        % Jacobi-Matrix füllen 
        % 1. Ableitung nach x_i (Startknoten) ist G
        % Spalten: idx_start, idx_start+1
        
        % Zeile row_y (y-Gleichung)
        idx_counter = idx_counter+1; I_idx(idx_counter)=row_y; J_idx(idx_counter)=idx_start;   V_val(idx_counter)=G(1,1);
        idx_counter = idx_counter+1; I_idx(idx_counter)=row_y; J_idx(idx_counter)=idx_start+1; V_val(idx_counter)=G(1,2);
        
        % Zeile row_yp (y'-Gleichung)
        idx_counter = idx_counter+1; I_idx(idx_counter)=row_yp; J_idx(idx_counter)=idx_start;   V_val(idx_counter)=G(2,1);
        idx_counter = idx_counter+1; I_idx(idx_counter)=row_yp; J_idx(idx_counter)=idx_start+1; V_val(idx_counter)=G(2,2);
        
        % 2. Ableitung nach x_{i+1} (Endknoten) ist -Identity
        % Spalten: idx_end, idx_end+1
        
        idx_counter = idx_counter+1; I_idx(idx_counter)=row_y;  J_idx(idx_counter)=idx_end;    V_val(idx_counter)=-1;
        idx_counter = idx_counter+1; I_idx(idx_counter)=row_yp; J_idx(idx_counter)=idx_end+1;  V_val(idx_counter)=-1;
        
        % Daten für Output sammeln (nur im letzten Schritt oder zur Visualisierung)
        if k == maxIt || converged
             % Um doppelte Zeitpunkte zu vermeiden, entfernen wir den ersten Punkt (außer beim allerersten Intervall)
            if i == 1
                t_full = [t_full; t_sol];
                y_full = [y_full; x_sol(:, 1:2)]; % Nur y und y' speichern
            else
                t_full = [t_full; t_sol(2:end)];
                y_full = [y_full; x_sol(2:end, 1:2)];
            end
        end
    end
    
    % Lösen des linearen Gleichungssystems ---
    
    % Residuum Norm prüfen
    res_norm = max(abs(F));
    if res_norm < tol
        converged = true;
        break;
    end
    
    % Sparse Matrix bauen
    % Wir schneiden die Arrays auf die genutzte Länge zu
    J_sparse = sparse(I_idx(1:idx_counter), J_idx(1:idx_counter), V_val(1:idx_counter), 2*M, 2*M);
    
    % Newton Schritt: J * dZ = -F
    % Matlab's backslash operator nutzt effiziente sparse Solver
    dZ = -J_sparse \ F;
    
    % Update
    Z = Z + dZ;
    
    % Abbruch bei zu kleiner Änderung
    if max(abs(dZ)) < tol && res_norm < tol
        converged = true;
        break;
    end
end

% Wenn t_full noch nicht existiert (z.B. Abbruch), berechnen wir es final
if isempty(t_full)
    % Ein letzter Durchlauf zur Rekonstruktion der Trajektorie
    t_full = []; y_full = [];
    for i = 1:N
        idx_start = 2*(i-1) + 1;
        y0_val  = Z(idx_start);
        yp0_val = Z(idx_start + 1);
        [t_sol, x_sol] = ode_solver(ode_variational, [T_grid(i), T_grid(i+1)], [y0_val; yp0_val; 1; 0; 0; 1], opts);
        if i == 1
            t_full = [t_full; t_sol];
            y_full = [y_full; x_sol(:, 1:2)];
        else
            t_full = [t_full; t_sol(2:end)];
            y_full = [y_full; x_sol(2:end, 1:2)];
        end
    end
end

t = t_full;
y = y_full(:,1); 

info.iter = iter;
info.time = toc;

end

%% Hilfsfunktion: Erweitertes DGL-System 
function dX = variational_sys(t, X, f, dy, dyp)
    % X = [y; y'; v11; v21; v12; v22]
    
    y = X(1);
    yp = X(2);
    
    % Werte der Ableitungen berechnen
    f_val = f(t, y, yp);
    df_dy = dy(t, y, yp);
    df_dyp = dyp(t, y, yp);
    
    % Matrix der Variationsgleichung A = [0, 1; df/dy, df/dy']
    % V' = A * V
    % V ist hier "flach" gespeichert: V = [X(3), X(5); X(4), X(6)]
    
    % Komponenten der Matrix-Multiplikation A*V manuell für Performance:
    % V11' = V21
    % V21' = df_dy * V11 + df_dyp * V21
    % V12' = V22
    % V22' = df_dy * V12 + df_dyp * V22
    
    dX = [ ...
        yp; ...                     % y'
        f_val; ...                  % y''
        X(4); ...                   % v11' = v21
        df_dy*X(3) + df_dyp*X(4); ... % v21'
        X(6); ...                   % v12' = v22
        df_dy*X(5) + df_dyp*X(6)    % v22'
    ];
end