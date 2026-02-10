function [t, y, info] = multiple_shooting_newton_fd(prob, params)

% Löst das RWP mit der Multiple Shooting Methode und dem Newton-Verfahren.
% Dabei werden die Ableitungen durch numerische Differentation bestimmt.
%
% Eingabe: problem- und param-Struktur
% Ausgabe: t - Zeiten, y - Numerische Lösung, info-Struktur

tic;

% Daten entpacken und Initialisierung
t_span = prob.t_span;
bv = prob.bv;
f = prob.f;

alpha = bv(1);
beta = bv(2);

tol = params.tol;
maxIt = params.maxIt;
N = params.N;   % Anzahl der Intervalle
M = N + 1;      % Anzahl der Gitterpunkte

% Solver Wahl
if strcmp(params.solver, 'ode15s')
    ode_solver = @ode15s;
else
    ode_solver = @ode45; 
end

opts = params.opts;

% Standard DGL-System (1. Ordnung): Y' = [y'; f(t,y,y')]
ode_sys = @(t, Y) [Y(2); f(t, Y(1), Y(2))];

% Zeitgitter erstellen
T_grid = linspace(t_span(1), t_span(2), M);

% Lösungsvektor Z initialisieren: [y1; yp1; y2; yp2; ...; yM; ypM]
% Größe: 2*M x 1
Z = zeros(2*M, 1);

% Initiale Schätzung
slope_init = params.s0;


% Initialisierung: y linear interpoliert, y' konstant
y_guess = linspace(alpha, beta, M);
Z(1:2:end) = y_guess;       % y Werte
Z(2:2:end) = slope_init;    % y' Werte

iter = 0;

% Newton-Schleife
for k = 1:maxIt
    iter = k;
    
    % Residuum-Vektor F initialisieren
    F = zeros(2*M, 1);
    
    % Sparse-Matrix-Triplets
    % Schätzung Non-Zeros: 2 (Rand) + N * 8 (Blöcke)
    nz_max = 2 + 8*N;
    I_idx = zeros(nz_max, 1);
    J_idx = zeros(nz_max, 1);
    V_val = zeros(nz_max, 1);
    idx_counter = 0;
    
    % Randbedingungen ---
    
    % 1. Linker Rand: y(1) - alpha = 0
    row_idx = 1;
    F(row_idx) = Z(1) - alpha;
    idx_counter = idx_counter + 1;
    I_idx(idx_counter) = row_idx; J_idx(idx_counter) = 1; V_val(idx_counter) = 1;
    
    % 2. Rechter Rand: y(M) - beta = 0
    row_idx = 2*M;
    F(row_idx) = Z(2*M - 1) - beta;
    idx_counter = idx_counter + 1;
    I_idx(idx_counter) = row_idx; J_idx(idx_counter) = 2*M - 1; V_val(idx_counter) = 1;
    
    % Speicher für Output
    t_full = [];
    y_full = [];
    
    % Schleife über alle Intervalle (Shooting + FD) ---
    for i = 1:N
        % Indizes
        idx_start = 2*(i-1) + 1; % Z Indizes für [y_i, yp_i]
        idx_end   = 2*i + 1;     % Z Indizes für [y_{i+1}, yp_{i+1}]
        
        % Aktuelle Startwerte s_i = [y, y']
        s_current = Z(idx_start : idx_start+1);
        
        % Integrations-Intervall
        t_int = [T_grid(i), T_grid(i+1)];
        
        % Integration y(x_{k+1}; s_k)
        [t_sol, y_sol] = ode_solver(ode_sys, t_int, s_current, opts);
        s_next_calc = y_sol(end, :)'; % Berechneter Wert am Ende
        
        % Residuum füllen
        % Gleichung: y(x_{k+1}) - s_{k+1} = 0
        row_y  = 2*i;     
        row_yp = 2*i + 1;
        
        F(row_y)  = s_next_calc(1) - Z(idx_end);
        F(row_yp) = s_next_calc(2) - Z(idx_end+1);
        
        %  Numerische Differentation für G_i
        % G_i approx [ (y_pert1 - y_nom)/d1,  (y_pert2 - y_nom)/d2 ]
        G = zeros(2, 2);
        
        for j = 1:2 % Loop über die zwei Zustände (y und y')
            
            % Wahl des Perturbationsschritts delta
            val = s_current(j);
            if abs(val) < 1e-5
                delta = 1e-6; % Nicht zu klein wählen um Rauschen zu vermeiden
            else
                delta = sqrt(eps) * abs(val);
            end
            
            % Perturbation
            s_pert = s_current;
            s_pert(j) = s_pert(j) + delta;
            
            % Integration der gestörten Trajektorie
            [~, y_sol_pert] = ode_solver(ode_sys, t_int, s_pert, opts);
            s_next_pert = y_sol_pert(end, :)';
            
            % Differenzenquotient (Spalte j von G)
            G(:, j) = (s_next_pert - s_next_calc) / delta;
        end
        
        % Jacobi-Matrix füllen
        
        % 1. Ableitung nach s_i (G) an Position (k, k)
        % Zeile y
        idx_counter=idx_counter+1; I_idx(idx_counter)=row_y; J_idx(idx_counter)=idx_start;   V_val(idx_counter)=G(1,1);
        idx_counter=idx_counter+1; I_idx(idx_counter)=row_y; J_idx(idx_counter)=idx_start+1; V_val(idx_counter)=G(1,2);
        % Zeile y'
        idx_counter=idx_counter+1; I_idx(idx_counter)=row_yp; J_idx(idx_counter)=idx_start;   V_val(idx_counter)=G(2,1);
        idx_counter=idx_counter+1; I_idx(idx_counter)=row_yp; J_idx(idx_counter)=idx_start+1; V_val(idx_counter)=G(2,2);
        
        % 2. Ableitung nach s_{i+1} (-Identity) an Position (k, k+1)
        idx_counter=idx_counter+1; I_idx(idx_counter)=row_y;  J_idx(idx_counter)=idx_end;    V_val(idx_counter)=-1;
        idx_counter=idx_counter+1; I_idx(idx_counter)=row_yp; J_idx(idx_counter)=idx_end+1;  V_val(idx_counter)=-1;
        
        % Daten speichern (vermeide doppelte Zeitpunkte)
        if k == maxIt
            if i == 1
                t_full = [t_full; t_sol];
                y_full = [y_full; y_sol]; 
            else
                t_full = [t_full; t_sol(2:end)];
                y_full = [y_full; y_sol(2:end, :)];
            end
        end
    end
    
    % Lösen des Systems
    
    res_norm = max(abs(F));
    if res_norm < tol
        break;
    end
    
    % Sparse Matrix
    J_sparse = sparse(I_idx(1:idx_counter), J_idx(1:idx_counter), V_val(1:idx_counter), 2*M, 2*M);
    
    % Newton Schritt
    dZ = -J_sparse \ F;
    
    % Update
    Z = Z + dZ;
    
    if max(abs(dZ)) < tol && res_norm < tol
        break;
    end
end

% Fallback falls t_full leer (z.B. sofortige Konvergenz oder Fehler)
if isempty(t_full)
    t_full = []; y_full = [];
    for i = 1:N
        idx_start = 2*(i-1) + 1;
        s_curr = Z(idx_start : idx_start+1);
        [t_sol, y_sol] = ode_solver(ode_sys, [T_grid(i), T_grid(i+1)], s_curr, opts);
        if i == 1
            t_full = [t_full; t_sol];
            y_full = [y_full; y_sol];
        else
            t_full = [t_full; t_sol(2:end)];
            y_full = [y_full; y_sol(2:end, :)];
        end
    end
end

t = t_full;
y = y_full(:,1);

info.iter = iter;
info.time = toc;

end