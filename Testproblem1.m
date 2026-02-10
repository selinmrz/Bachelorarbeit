% Problem:
% -y''(x) + 400 y(x) = -400 cos^2(pi*x) - 2 pi^2 cos(2 pi x)
% y(0) = 0, y(1) = 0

clear; clc; close all;

%% 1. Problem Definition
% =========================================================================

prob.t_span = [0, 1];
prob.bv = [0, 0];

% Exakte Lösung
E20 = exp(-20);
A = E20 / (1 + E20);
B = 1 / (1 + E20);
prob.y_exact = @(x) A * exp(20*x) + B * exp(-20*x) - cos(pi*x).^2;

% Rechte Seite
prob.f_fdm = @(x) -400 * cos(pi*x).^2 - 2 * pi^2 * cos(2*pi*x);
prob.f_sc  = prob.f_fdm;

% Shooting-Formulierung
prob.f   = @(t, y, yp) 400*y - prob.f_fdm(t);
prob.dy  = @(t, y, yp) 400 + 0*y;
prob.dyp = @(t, y, yp) 0 + 0*y;

% Koeffizienten für FDM / FEM
prob.p     = @(x) 1 + 0*x;
prob.q     = @(x) 0*x;
prob.r     = @(x) 400 + 0*x;
prob.gamma = @(x) 400 + 0*x;

%% 2. Parameter
% =========================================================================

params.N      = 21;
params.solver = 'ode15s';
params.opts   = odeset('RelTol',1e-8,'AbsTol',1e-10);
params.tol    = 1e-8;
params.maxIt  = 100;

params.s0 = 0;
params.s1 = 50;

params.fem = 2;
params.exact_integration = true;

%% 3. Task 1: Single Shooting Vergleich
% =========================================================================

[t1,y1] = single_shooting(prob,params);
[t2,y2] = single_shooting_newton(prob,params);
[t3,y3] = single_shooting_newton_fd(prob,params);
[t4,y4] = single_shooting_bisection(prob,params);
[t5,y5] = single_shooting_linear(prob,params);

err1 = abs(y1 - prob.y_exact(t1));
err2 = abs(y2 - prob.y_exact(t2));
err3 = abs(y3 - prob.y_exact(t3));
err4 = abs(y4 - prob.y_exact(t4));
err5 = abs(y5 - prob.y_exact(t5));

fig = figure('Visible','off');
semilogy(t1,err1+eps); hold on;
semilogy(t2,err2+eps);
semilogy(t3,err3+eps,'--');
semilogy(t4,err4+eps,':');
semilogy(t5,err5+eps,'-.');
grid on;
legend('fzero','Newton','Newton FD','Bisektion','Linear');
title('Task 1: Single Shooting Fehler');
xlabel('x'); ylabel('Fehler');
saveas(fig,'Task1_SingleShooting_Fehler.png');

%% 4. Task 2: Multiple Shooting Vergleich
% =========================================================================

[tm1,ym1] = multiple_shooting_newton(prob,params);
[tm2,ym2] = multiple_shooting_newton_fd(prob,params);

errm1 = abs(ym1 - prob.y_exact(tm1));
errm2 = abs(ym2 - prob.y_exact(tm2));

fig = figure('Visible','off');
semilogy(tm1,errm1+eps); hold on;
semilogy(tm2,errm2+eps,'--');
grid on;
legend('MS Newton','MS Newton FD');
title('Task 2: Multiple Shooting Fehler');
xlabel('x'); ylabel('Fehler');
saveas(fig,'Task2_MultipleShooting_Fehler.png');

%% 5. Task 3 & 4: Methodenvergleich
% =========================================================================

prob_ls = prob;
prob_ls.f = prob.f_fdm;

x_lin = t5;  y_lin = y5;
x_ms  = tm1; y_ms  = ym1;

[x_fdm,y_fdm] = fdm_sl(prob_ls,params);
[x_fem,y_fem] = fem(prob_ls,params);

fig = figure('Visible','off');
plot(x_lin,y_lin); hold on;
plot(x_ms,y_ms,'--');
plot(x_fdm,y_fdm,':','LineWidth',1.5);
plot(x_fem,y_fem,'-.');
fplot(prob.y_exact,[0 1],'k','LineWidth',0.5);
grid on;
legend('Linear SS','MS Newton','FDM','FEM','Exakt');
title('Task 3: Lösungen');
xlabel('x'); ylabel('y');
saveas(fig,'Task3_Loesungen.png');

fig = figure('Visible','off');
semilogy(x_lin,abs(y_lin-prob.y_exact(x_lin))+eps); hold on;
semilogy(x_ms, abs(y_ms -prob.y_exact(x_ms ))+eps,'--');
semilogy(x_fdm,abs(y_fdm-prob.y_exact(x_fdm))+eps,':');
semilogy(x_fem,abs(y_fem-prob.y_exact(x_fem))+eps,'-.');
grid on;
legend('Linear SS','MS Newton','FDM','FEM');
title('Task 4: Fehlervergleich');
xlabel('x'); ylabel('Fehler');
saveas(fig,'Task4_Fehlervergleich.png');

%% 6. Task 5: Startwert-Sensitivität (Tabelle)
% =========================================================================

s_values = [-100 -50 -10 0 10 50 100];

fprintf('\nTask 5: Startwert-Sensitivität\n');
fprintf('%8s | %15s | %15s\n','s0','Single Newton','Multi Newton');
fprintf('---------------------------------------------\n');

for s = s_values
    params.s0 = s;

    [ts,ys] = single_shooting(prob,params);
    err_s = max(abs(ys - prob.y_exact(ts)));

    [tm,ym] = multiple_shooting_newton(prob,params);
    err_m = max(abs(ym - prob.y_exact(tm)));

    fprintf('%8.1f | %15.3e | %15.3e\n',s,err_s,err_m);
end
