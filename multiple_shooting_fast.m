function [tk, yk] = multiple_shooting_fast(f, tspan, y0, yT, N, lambda)
% MULTIPLE_SHOOTING_FAST  Optimierte Multiple Shooting Methode für y'' = f(t,y,y')
%   f         : function handle (t,y,y')
%   tspan     : [t0 t1]
%   y0, yT    : Randwerte
%   N         : Anzahl der Subintervalle
%   lambda    : Parameter für bessere Startwerte (falls BVP linear)
%
%   Output:
%   tk, yk    : Lösungspunkte (tk) und Lösung (yk)

% Partition des Intervalls
x_nodes = linspace(tspan(1), tspan(2), N+1);

% --- Optimale Startwerte für exponentielles Wachstum ---
% Nur für lineares Problem y'' = lambda y
if nargin >= 6 && lambda > 0
    y_guess = y0*sinh(sqrt(lambda)*(x_nodes(end)-x_nodes))/sinh(sqrt(lambda)*(x_nodes(end)-x_nodes(1))) ...
              + yT*sinh(sqrt(lambda)*(x_nodes-x_nodes(1)))/sinh(sqrt(lambda)*(x_nodes(end)-x_nodes(1)));
else
    % lineare Interpolation
    y_guess = linspace(y0, yT, N+1);
end

% Unbekannte inneren Knoten
y_vars_guess = y_guess(2:end-1);

% --- Residuen-Funktion ---
options = optimoptions('fsolve','Display','off','TolFun',1e-12,'TolX',1e-12);
y_inner = fsolve(@residuals, y_vars_guess, options);

% Vollständige Knoten
y_nodes = [y0, y_inner, yT];

% --- Lösung auf Teilintervallen ---
tk = [];
yk = [];
for i = 1:N
    x_span = [x_nodes(i), x_nodes(i+1)];
    
    % Ableitung am linken Knoten approximieren
    dy0 = (y_nodes(i+1) - y_nodes(i)) / (x_nodes(i+1) - x_nodes(i));
    
    % ODE auf Subintervall
    [t_sub, y_sub] = ode45(@(t,y) [y(2); f(t,y(1),y(2))], x_span, [y_nodes(i); dy0]);
    
    % Duplikate vermeiden
    if i>1
        t_sub = t_sub(2:end);
        y_sub = y_sub(2:end,:);
    end
    tk = [tk; t_sub];
    yk = [yk; y_sub];
end

%% --- Nested Function: Residuen ---
function F = residuals(y_vars)
    % Knoten vollständig
    y_full = [y0, y_vars, yT];
    F = zeros(N-1,1);
    
    % Integration pro Subintervall
    for j = 1:N-1
        x_span_j = [x_nodes(j), x_nodes(j+1)];
        dy0_j = (y_full(j+1)-y_full(j))/(x_nodes(j+1)-x_nodes(j));
        [~, y_sol] = ode45(@(t,y) [y(2); f(t,y(1),y(2))], x_span_j, [y_full(j); dy0_j]);
        F(j) = y_sol(end,1) - y_full(j+1); % Matching condition
    end
end

end
