function [tk, yk] = multiple_shooting(f, t_span, bc, N, varargin)
% MULTIPLE_SHOOTING Löst ein univariates RWP 2. Ordnung mit der Mehrzielmethode.
%
%   DGL-Form: y'' = f(t, y, y')
%   Randbedingungen: y(a) = y0, y(b) = yT
%
% Eingaben:
%   f       - Function Handle für f(t, y, yp). Bsp: @(t,y,yp) -y
%   t_span  - Vektor [a, b] für Start- und Endzeit.
%   bc      - Vektor [y0, yT] für die Randwerte.
%   N       - Anzahl der Zeitintervalle (Schieß-Segmente).
%   varargin- Optional: 'MaxIter' (Standard: 20), 'Tol' (Standard: 1e-6)
%
% Ausgaben:
%   tk      - Zeitvektor der Knotenpunkte (N+1 Punkte).
%   yk      - Lösungsmatrix [y, y'] an den Knotenpunkten ((N+1) x 2).
%             yk(:,1) sind die y-Werte, yk(:,2) sind die y'-Werte.

    % --- 1. Parameter parsen ---
    p = inputParser;
    addOptional(p, 'MaxIter', 20);
    addOptional(p, 'Tol', 1e-6);
    parse(p, varargin{:});
    maxIt = p.Results.MaxIter;
    tol   = p.Results.Tol;

    a = t_span(1);
    b = t_span(2);
    y0_val = bc(1);
    yT_val = bc(2);

    % --- 2. Initialisierung ---
    % Zeitgitter erstellen
    t_nodes = linspace(a, b, N+1)'; 
    
    % Anzahl der Unbekannten: (N+1) Knoten * 2 Variablen (y und y')
    % Wir speichern die Schätzungen S als Matrix (N+1) x 2
    % Zeile k entspricht dem Vektor s_k = [y(tk), y'(tk)]
    S = zeros(N+1, 2);
    
    % Startschätzung (Initial Guess): 
    % Lineare Interpolation für y zwischen y0 und yT
    % Konstante Steigung für y'
    slope_guess = (yT_val - y0_val) / (b - a);
    S(:, 1) = linspace(y0_val, yT_val, N+1)';
    S(:, 2) = slope_guess;

    % Umformung der DGL 2. Ordnung in System 1. Ordnung
    % Y = [y; y'] -> dY/dt = [y'; f(t, y, y')]
    ode_sys = @(t, Y) [Y(2); f(t, Y(1), Y(2))];
    
    fprintf('Starte Multiple Shooting mit N=%d Intervallen...\n', N);

    % --- 3. Newton-Verfahren ---
    for iter = 1:maxIt
        
        % Vektor für das Residuum (Fehler) F
        % Aufbau des Gleichungssystems G(S) = 0
        % Wir haben 2 Randbedingungen + 2*N Stetigkeitsbedingungen
        % Gesamtdimension: 2(N+1)
        
        % Wir bauen F und die Jacobi-Matrix J auf.
        % Um Indizes einfach zu halten, arbeiten wir mit einem linearen Vektor
        % der Unbekannten x = reshape(S', [], 1).
        n_vars = 2 * (N+1);
        F = zeros(n_vars, 1);
        J = zeros(n_vars, n_vars); % Jacobi-Matrix (könnte sparse sein)
        
        % A. Linke Randbedingung: y(a) - y0 = 0
        % Index im Vektor x: 1 (entspricht S(1,1))
        idx_row = 1;
        F(idx_row) = S(1, 1) - y0_val;
        J(idx_row, 1) = 1;
        
        % B. Stetigkeitsbedingungen (Shooting)
        % Für jedes Intervall k=1 bis N integrieren wir von t_k bis t_{k+1}
        for k = 1:N
            t_start = t_nodes(k);
            t_end   = t_nodes(k+1);
            s_k     = S(k, :)';     % Startwert am Anfang des Intervalls
            s_next  = S(k+1, :)';   % Erwarteter Wert am Ende (aus Schätzung)
            
            % Integration des Segments
            [~, Y_sol] = ode45(ode_sys, [t_start, t_end], s_k);
            phi_k = Y_sol(end, :)'; % Wert der Integration am Ende des Intervalls
            
            % Residuum: Integrationsergebnis - Schätzung am nächsten Knoten
            % Indizes im großen F Vektor:
            % Block beginnt nach der ersten RB (Index 1).
            % Pro Intervall 2 Gleichungen.
            r_idx = 1 + (k-1)*2 + (1:2); 
            
            F(r_idx) = phi_k - s_next;
            
            % --- Berechnung der Jacobi-Blöcke mittels Differenzenquotient ---
            % Ableitung nach s_k (Sensitivitätsmatrix M_k)
            % Wir stören s_k leicht und schauen, wie sich das Ende ändert.
            delta = 1e-7;
            M_k = zeros(2,2);
            
            for i = 1:2
                s_perturbed = s_k;
                s_perturbed(i) = s_perturbed(i) + delta;
                [~, Y_p] = ode45(ode_sys, [t_start, t_end], s_perturbed);
                phi_p = Y_p(end, :)';
                M_k(:, i) = (phi_p - phi_k) / delta;
            end
            
            % Füllen der Jacobi-Matrix
            % Spalten-Indizes für s_k (aktueller Knoten)
            c_idx_curr = (k-1)*2 + (1:2);
            % Spalten-Indizes für s_{k+1} (nächster Knoten)
            c_idx_next = k*2 + (1:2);
            
            J(r_idx, c_idx_curr) = M_k;      % Sensitivität
            J(r_idx, c_idx_next) = -eye(2);  % Ableitung nach s_{k+1} ist -I
        end
        
        % C. Rechte Randbedingung: y(b) - yT = 0
        % Die letzte Variable im Vektor x ist y'(b), die vorletzte y(b).
        % Wir wollen S(N+1, 1) - yT = 0
        idx_row = n_vars; 
        % Achtung: Der Index im Vektor x für S(N+1, 1) ist (N+1)*2 - 1 = 2N + 1
        idx_col_yT = 2*(N+1) - 1; 
        
        F(idx_row) = S(end, 1) - yT_val;
        J(idx_row, idx_col_yT) = 1;
        
        % --- Konvergenzcheck ---
        normF = norm(F);
        % Optional: Fortschritt anzeigen
        % fprintf('Iter %d: Residuum Norm = %.4e\n', iter, normF);
        
        if normF < tol
            fprintf('Konvergenz erreicht nach %d Iterationen.\n', iter);
            break;
        end
        
        % --- Newton-Schritt ---
        % Löse J * dX = -F
        dX = J \ (-F);
        
        % Update der Lösung S
        % dX ist ein Vektor, muss wieder in (N+1)x2 Matrix umgeformt werden
        dS = reshape(dX, 2, N+1)';
        S = S + dS;
    end
    
    if iter == maxIt && normF > tol
        warning('Maximale Iterationszahl erreicht, Konvergenz evtl. nicht gegeben.');
    end

    % --- Ausgabe vorbereiten ---
    tk = t_nodes;
    yk = S; % Spalte 1: y, Spalte 2: y'
end


% function [x, y] = multiple_shooting(a, b, alpha, beta, f, N)
% %MULTIPLE_SHOOTING Solves a 2nd order BVP using the multiple shooting method
% %
% % Inputs:
% %   a, b   - left and right boundary points
% %   alpha  - y(a)
% %   beta   - y(b)
% %   f      - function handle: y'' = f(x, y, y')
% %   N      - number of subintervals
% %
% % Outputs:
% %   x      - mesh points
% %   y      - solution at mesh points
% 
%     % --- Internal conversion: 2nd-order ODE -> 1st-order system ---
%     f_shoot = @(x, Y) [Y(2); f(x, Y(1), Y(2))];  % Y = [y; y']
% 
%     % Initial guess for unknown boundary values at internal points
%     y_guess = linspace(alpha, beta, N+1);
%     
%     % Solve using fsolve
%     options = optimoptions('fsolve', 'Display', 'off', 'TolFun', 1e-6);
%     y_corrected = fsolve(@(y) shooting_residuals(y, a, b, N, alpha, beta, f_shoot), ...
%                          y_guess(2:end-1), options);
% 
%     % Construct full solution
%     y = [alpha, y_corrected, beta];
%     x = linspace(a, b, N+1);
% 
% end
% 
% 
% %% --- Helper functions ---
% 
% function F = shooting_residuals(y_vars, a, b, N, y_a, y_b, f)
%     % Computes residuals at the subinterval boundaries for multiple shooting
%     x_vals = linspace(a, b, N+1);
%     y_full = [y_a, y_vars, y_b];
%     F = zeros(N-1,1);
% 
%     for i = 1:N
%         x_span = [x_vals(i), x_vals(i+1)];
%         y_init = [y_full(i); estimate_derivative(x_vals, y_full, i)];
%         [~, y_sol] = ode45(f, x_span, y_init);
%         F(i) = y_sol(end,1) - y_full(i+1);
%     end
% end
% 
% function dy_dx = estimate_derivative(x_vals, y_vals, i)
%     % Estimate derivative using finite differences
%     if i == 1
%         dy_dx = (y_vals(i+1) - y_vals(i)) / (x_vals(i+1) - x_vals(i));
%     else
%         dy_dx = (y_vals(i) - y_vals(i-1)) / (x_vals(i) - x_vals(i-1));
%     end
% end
% 
% 
% % function [x, y] = multiple_shooting(a, b, alpha, beta, f, N)
% % %MULTIPLE_SHOOTING Solves a first order BVP using the multiple shooting method
% % %
% % % Inputs:
% % %   a, b   - left and right boundary points
% % %   alpha  - y(a)
% % %   beta   - y(b)
% % %   f      - function handle for first-order system: dy/dx = f(x,y)
% % %   N      - number of subintervals
% % %
% % % Outputs:
% % %   x      - mesh points
% % %   y      - solution at mesh points
% % 
% %     % Initial guess for unknown boundary values at internal points
% %     y_guess = linspace(alpha, beta, N+1);
% %     
% %     % Solve using fsolve
% %     options = optimoptions('fsolve', 'Display', 'off', 'TolFun', 1e-6);
% %     y_corrected = fsolve(@(y) shooting_residuals(y, a, b, N, alpha, beta, f), ...
% %                          y_guess(2:end-1), options);
% % 
% %     % Construct full solution
% %     y = [alpha, y_corrected, beta];
% %     x = linspace(a, b, N+1);
% % 
% % end
% % 
% % 
% % %% --- Helper functions ---
% % 
% % function F = shooting_residuals(y_vars, a, b, N, y_a, y_b, f)
% %     % Computes residuals at the subinterval boundaries for multiple shooting
% %     x_vals = linspace(a, b, N+1);
% %     y_full = [y_a, y_vars, y_b];
% %     F = zeros(N-1,1);
% % 
% %     for i = 1:N
% %         x_span = [x_vals(i), x_vals(i+1)];
% %         y_init = [y_full(i); estimate_derivative(x_vals, y_full, i)];
% %         [~, y_sol] = ode45(f, x_span, y_init);
% %         F(i) = y_sol(end,1) - y_full(i+1);
% %     end
% % end
% % 
% % function dy_dx = estimate_derivative(x_vals, y_vals, i)
% %     % Estimate derivative using finite differences
% %     if i == 1
% %         dy_dx = (y_vals(i+1) - y_vals(i)) / (x_vals(i+1) - x_vals(i));
% %     else
% %         dy_dx = (y_vals(i) - y_vals(i-1)) / (x_vals(i) - x_vals(i-1));
% %     end
% % end
% % 
% % 
% % % function [tk, yk] = multiple_shooting(f, tspan, y0, yT, N)
% % % % MULTIPLE_SHOOTING Solve a 2nd-order BVP using robust Multiple Shooting
% % % %
% % % % y'' = f(t,y),  y(t0)=y0, y(t1)=yT
% % % % N = number of subintervals
% % % 
% % %     % Partition interval
% % %     x_nodes = linspace(tspan(1), tspan(2), N+1);
% % %     
% % %     % Initial guess for inner nodes (linear interpolation)
% % %     y_guess = linspace(y0, yT, N+1);
% % %     y_vars_guess = y_guess(2:end-1); % unknowns
% % %     
% % %     % Solve nonlinear system using fsolve
% % %     options = optimoptions('fsolve','Display','off','TolFun',1e-12);
% % %     y_inner = fsolve(@(y_vars) residuals(y_vars), y_vars_guess, options);
% % %     
% % %     % Full solution including boundaries
% % %     y_full = [y0, y_inner, yT];
% % %     
% % %     % Solve ODE on each subinterval for output
% % %     tk = []; yk = [];
% % %     for i = 1:N
% % %         x_span = [x_nodes(i), x_nodes(i+1)];
% % %         % Estimate derivative at left of interval
% % %         dy0 = (y_full(i+1) - y_full(i)) / (x_nodes(i+1) - x_nodes(i));
% % %         y_init = [y_full(i); dy0];
% % %         [t_sub, y_sub] = ode45(@(t,y) [y(2); f(t,y(1),y(2))], x_span, y_init);
% % %         
% % %         % Avoid duplicate points
% % %         if i>1
% % %             t_sub = t_sub(2:end);
% % %             y_sub = y_sub(2:end,:);
% % %         end
% % %         tk = [tk; t_sub];
% % %         yk = [yk; y_sub];
% % %     end
% % % 
% % %     %% Nested function: compute residuals at subinterval boundaries
% % %     function F = residuals(y_vars)
% % %         y_nodes = [y0, y_vars, yT];
% % %         F = zeros(N-1,1);
% % %         for j = 1:N-1
% % %             x_span = [x_nodes(j), x_nodes(j+1)];
% % %             dy0 = (y_nodes(j+1)-y_nodes(j)) / (x_nodes(j+1)-x_nodes(j));
% % %             y_init = [y_nodes(j); dy0];
% % %             [~, y_sol] = ode45(@(t,y) [y(2); f(t,y(1),y(2))], x_span, y_init);
% % %             F(j) = y_sol(end,1) - y_nodes(j+1); % Matching condition
% % %         end
% % %     end
% % % 
% % % end
% % % 
% % % 
% % % % function [tk, yk] = multiple_shooting(f, tspan, y0, yT, N)
% % % % % MULTIPLE_SHOOTING  Solve a 2nd-order BVP using the Multiple Shooting Method
% % % % %
% % % % %   y'' = f(t,y),  y(t0)=y0,  y(t1)=yT
% % % % %   N = number of subintervals (number of shooting points - 1)
% % % % 
% % % %     % Partition the interval
% % % %     x_vals = linspace(tspan(1), tspan(2), N+1);
% % % %     
% % % %     % Initial guess for unknown values at inner nodes
% % % %     y_guess = linspace(y0, yT, N+1);
% % % %     
% % % %     % Solve the nonlinear system using fsolve
% % % %     options = optimoptions('fsolve','Display','off','TolFun',1e-10);
% % % %     y_inner_corrected = fsolve(@(y_vars) shooting_residuals(y_vars, x_vals, y0, yT, f), ...
% % % %                                y_guess(2:end-1), options);
% % % %     
% % % %     % Full solution including boundaries
% % % %     y_full = [y0, y_inner_corrected, yT];
% % % %     
% % % %     % Solve ODE on each subinterval for plotting / output
% % % %     tk = []; yk = [];
% % % %     for i = 1:N
% % % %         x_span = [x_vals(i), x_vals(i+1)];
% % % %         y_init = [y_full(i); estimate_derivative(x_vals, y_full, i)];
% % % %         [t_sub, y_sub] = ode45(f, x_span, y_init);
% % % %         if i>1
% % % %             % avoid duplicate points at boundaries
% % % %             t_sub = t_sub(2:end);
% % % %             y_sub = y_sub(2:end,:);
% % % %         end
% % % %         tk = [tk; t_sub];
% % % %         yk = [yk; y_sub];
% % % %     end
% % % % end
% % % % 
% % % % %% ----------------- Hilfsfunktionen -----------------
% % % % 
% % % % function F = shooting_residuals(y_vars, x_vals, y0, yT, f)
% % % %     % Compute residuals for Multiple Shooting
% % % %     N = length(x_vals)-1;
% % % %     y_full = [y0, y_vars, yT];
% % % %     F = zeros(N-1,1);
% % % %     
% % % %     for i = 1:N
% % % %         x_span = [x_vals(i), x_vals(i+1)];
% % % %         y_init = [y_full(i); estimate_derivative(x_vals, y_full, i)];
% % % %         [~, y_sol] = ode45(f, x_span, y_init);
% % % %         % Matching condition: solution at end matches next node
% % % %         F(i) = y_sol(end,1) - y_full(i+1);
% % % %     end
% % % % end
% % % % 
% % % % function dy_dx = estimate_derivative(x_vals, y_vals, i)
% % % %     % Simple finite difference derivative estimation
% % % %     if i == 1
% % % %         dy_dx = (y_vals(i+1) - y_vals(i)) / (x_vals(i+1) - x_vals(i));
% % % %     else
% % % %         dy_dx = (y_vals(i) - y_vals(i-1)) / (x_vals(i) - x_vals(i-1));
% % % %     end
% % % % end
