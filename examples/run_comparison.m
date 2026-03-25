%% run_comparison.m
% Hybrid Microgrid Optimization — Comparison of NLP, MILP, and PSO
%
% This script runs all three optimization methods sequentially on the same
% 24-hour hybrid microgrid problem and produces:
%   1. A side-by-side comparison plot
%   2. A summary table of cost, solve time, and constraint satisfaction
%
% Requirements:
%   MATLAB Optimization Toolbox  (fmincon, intlinprog)
%   MATLAB Global Optimization Toolbox  (particleswarm)
%
% Run from the project root or the examples/ folder.
% The src/ folder must be on the MATLAB path.
%
% Author  : xundullah
% Created : 2024
% =========================================================================

clear; clc; close all;

% Add src folder to path so helper data setup can be reused
src_path = fullfile(fileparts(mfilename('fullpath')), '..', 'src');
addpath(src_path);

fprintf('=======================================================\n');
fprintf('  Hybrid Microgrid Optimization — Method Comparison\n');
fprintf('=======================================================\n\n');

%% =========================================================================
%  SHARED SYSTEM DATA  (identical for all three methods)
% =========================================================================

hours = 24;
time  = 1:hours;

% Capacities
P_diesel_max = 20;  P_diesel_min = 2;
P_solar_max  = 5;
P_wind_max   = 8;
P_batt_max   = 10;  E_batt_max = 40;
P_grid_max   = 15;

% Battery
SOC_min = 0.20; SOC_max = 0.90; SOC_init = 0.50;
eta_ch  = 0.95; eta_dis = 0.95;

% Costs
C_diesel = 80;  C_solar = 5;  C_wind = 10;
C_batt_wear = 15;
C_grid_norm = 60;  C_grid_peak = 150;
C_startup = 50;    C_shutdown  = 20;

% Peak hours
is_peak = zeros(1, hours);
is_peak(7:9) = 1;  is_peak(18:22) = 1;

C_grid = C_grid_norm * ones(1, hours);
C_grid(is_peak==1) = C_grid_peak;

% Solar profile
solar_profile = [0 0 0 0 0 0.1 0.3 0.6 0.8 0.95 1.0 1.0 ...
                 0.95 0.85 0.7 0.5 0.3 0.1 0 0 0 0 0 0];

% Wind
wind_speed = [8 9 10 11 10 9 7 6 5 4 5 6 7 8 9 10 11 12 11 10 9 8 7 7];
wind_profile = zeros(1, hours);
for h = 1:hours
    v = wind_speed(h);
    if v < 3 || v > 25
        wind_profile(h) = 0;
    elseif v >= 12
        wind_profile(h) = 1;
    else
        wind_profile(h) = (v - 3) / (12 - 3);
    end
end

% Load
load_profile = 5 * [0.6 0.5 0.5 0.5 0.6 0.8 1.2 1.4 1.3 1.0 ...
                    0.9 0.9 1.0 0.9 0.9 1.0 1.2 1.5 1.6 1.5 ...
                    1.3 1.1 0.9 0.7];

% Variable indices (common to NLP and PSO)
idx_diesel   = 1:24;   idx_solar  = 25:48;  idx_wind  = 49:72;
idx_batt_ch  = 73:96;  idx_batt_dis = 97:120; idx_grid = 121:144;
n_vars = 144;

lb = zeros(n_vars, 1);  ub = zeros(n_vars, 1);
ub(idx_diesel)   = P_diesel_max;
ub(idx_solar)    = P_solar_max  * solar_profile';
ub(idx_wind)     = P_wind_max   * wind_profile';
ub(idx_batt_ch)  = P_batt_max;
ub(idx_batt_dis) = P_batt_max;
ub(idx_grid)     = P_grid_max;

% Shared SOC constraint builder
[A_soc, b_soc] = build_soc_constraints(hours, idx_batt_ch, idx_batt_dis, ...
    n_vars, eta_ch, eta_dis, E_batt_max, SOC_min, SOC_max, SOC_init);

% Power balance equality
Aeq_bal = zeros(hours, n_vars);
for h = 1:hours
    Aeq_bal(h, idx_diesel(h))   =  1;
    Aeq_bal(h, idx_solar(h))    =  1;
    Aeq_bal(h, idx_wind(h))     =  1;
    Aeq_bal(h, idx_batt_ch(h))  = -1;
    Aeq_bal(h, idx_batt_dis(h)) =  1;
    Aeq_bal(h, idx_grid(h))     =  1;
end
beq_bal = load_profile';

%% =========================================================================
%  METHOD 1: NLP (fmincon)
% =========================================================================

fprintf('--- Running Method 1: NLP (fmincon) ---\n');

cost_fn_nlp = @(x) ...
    C_diesel * sum(x(idx_diesel)) + C_solar * sum(x(idx_solar)) + ...
    C_wind   * sum(x(idx_wind))   + C_batt_wear * sum(x(idx_batt_ch) + x(idx_batt_dis)) + ...
    C_grid'  * x(idx_grid);

opts_nlp = optimoptions('fmincon', 'Display', 'off', ...
    'Algorithm', 'interior-point', 'MaxIterations', 2000);

tic;
[x_nlp, fval_nlp, ef_nlp] = fmincon(cost_fn_nlp, zeros(n_vars,1), ...
    A_soc, b_soc, Aeq_bal, beq_bal, lb, ub, [], opts_nlp);
t_nlp = toc;

[r_nlp, cost_nlp] = extract_results(x_nlp, idx_diesel, idx_solar, idx_wind, ...
    idx_batt_ch, idx_batt_dis, idx_grid, hours, eta_ch, eta_dis, ...
    E_batt_max, SOC_init, load_profile, C_diesel, C_solar, C_wind, ...
    C_batt_wear, C_grid);

fprintf('  NLP  total cost: $%.2f   time: %.2f s   exit: %d\n', ...
    cost_nlp.total, t_nlp, ef_nlp);

%% =========================================================================
%  METHOD 2: MILP (intlinprog)
% =========================================================================

fprintf('--- Running Method 2: MILP (intlinprog) ---\n');

[f_milp, A_milp, b_milp, Aeq_milp, beq_milp, lb_milp, ub_milp, intcon_milp] = ...
    build_milp_problem(hours, load_profile, solar_profile, wind_profile, ...
    P_diesel_max, P_diesel_min, P_solar_max, P_wind_max, P_batt_max, P_grid_max, ...
    E_batt_max, SOC_min, SOC_max, SOC_init, eta_ch, eta_dis, ...
    C_diesel, C_solar, C_wind, C_batt_wear, C_grid, C_startup, C_shutdown);

opts_milp = optimoptions('intlinprog', 'Display', 'off', 'MaxTime', 300);

tic;
[x_milp, fval_milp, ef_milp] = intlinprog(f_milp, intcon_milp, ...
    A_milp, b_milp, Aeq_milp, beq_milp, lb_milp, ub_milp, opts_milp);
t_milp = toc;

if isempty(x_milp)
    warning('MILP returned no solution (exit flag: %d)', ef_milp);
    x_milp = zeros(length(f_milp), 1);
end

% Extract continuous variables for MILP (first 144 entries are same layout)
[r_milp, cost_milp] = extract_results(x_milp(1:n_vars), idx_diesel, idx_solar, ...
    idx_wind, idx_batt_ch, idx_batt_dis, idx_grid, hours, eta_ch, eta_dis, ...
    E_batt_max, SOC_init, load_profile, C_diesel, C_solar, C_wind, ...
    C_batt_wear, C_grid);

% Add startup/shutdown costs for MILP
% Variable layout: 6 continuous + 4 binary blocks (each of length hours=24)
% Block 8 (u_start): positions (7*hours+1):(8*hours) = 169:192
% Block 9 (u_stop):  positions (8*hours+1):(9*hours) = 193:216
idx_ustart_milp = (7*hours+1):(8*hours);
idx_ustop_milp  = (8*hours+1):(9*hours);
if length(x_milp) >= 10*hours   % full 240-element MILP vector
    cost_milp.startup  = C_startup  * sum(round(x_milp(idx_ustart_milp)));
    cost_milp.shutdown = C_shutdown * sum(round(x_milp(idx_ustop_milp)));
    cost_milp.total    = cost_milp.total + cost_milp.startup + cost_milp.shutdown;
end

fprintf('  MILP total cost: $%.2f   time: %.2f s   exit: %d\n', ...
    cost_milp.total, t_milp, ef_milp);

%% =========================================================================
%  METHOD 3: PSO (particleswarm)
% =========================================================================

fprintf('--- Running Method 3: PSO (particleswarm) ---\n');

penalty_balance = 1e5;
penalty_SOC_pso = 1e5;

obj_pso = @(x) pso_obj(x, hours, idx_diesel, idx_solar, idx_wind, ...
    idx_batt_ch, idx_batt_dis, idx_grid, C_diesel, C_solar, C_wind, ...
    C_batt_wear, C_grid, load_profile, eta_ch, eta_dis, E_batt_max, ...
    SOC_init, SOC_min, SOC_max, penalty_balance, penalty_SOC_pso);

rng(42);
opts_pso = optimoptions('particleswarm', 'SwarmSize', 200, ...
    'MaxIterations', 500, 'Display', 'off', ...
    'FunctionTolerance', 1e-6, 'MaxStallIterations', 50);

tic;
[x_pso, ~, ef_pso, out_pso] = particleswarm(obj_pso, n_vars, lb, ub, opts_pso);
t_pso = toc;

[r_pso, cost_pso] = extract_results(x_pso, idx_diesel, idx_solar, idx_wind, ...
    idx_batt_ch, idx_batt_dis, idx_grid, hours, eta_ch, eta_dis, ...
    E_batt_max, SOC_init, load_profile, C_diesel, C_solar, C_wind, ...
    C_batt_wear, C_grid);

fprintf('  PSO  total cost: $%.2f   time: %.2f s   exit: %d\n', ...
    cost_pso.total, t_pso, ef_pso);

%% =========================================================================
%  SUMMARY TABLE
% =========================================================================

fprintf('\n\n');
fprintf('╔══════════════════════════════════════════════════════════════╗\n');
fprintf('║              COMPARISON SUMMARY                             ║\n');
fprintf('╠══════════════════════╦══════════╦══════════╦══════════╣\n');
fprintf('║ Metric               ║   NLP    ║   MILP   ║   PSO    ║\n');
fprintf('╠══════════════════════╬══════════╬══════════╬══════════╣\n');
fprintf('║ Total Cost ($)       ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    cost_nlp.total, cost_milp.total, cost_pso.total);
fprintf('║ Diesel Cost ($)      ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    cost_nlp.diesel, cost_milp.diesel, cost_pso.diesel);
fprintf('║ Grid Cost ($)        ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    cost_nlp.grid, cost_milp.grid, cost_pso.grid);
fprintf('║ Solve Time (s)       ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    t_nlp, t_milp, t_pso);
fprintf('║ Diesel MWh           ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    r_nlp.diesel_e, r_milp.diesel_e, r_pso.diesel_e);
fprintf('║ Renewable MWh        ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    r_nlp.renew_e, r_milp.renew_e, r_pso.renew_e);
fprintf('║ Grid MWh             ║ %8.2f ║ %8.2f ║ %8.2f ║\n', ...
    r_nlp.grid_e, r_milp.grid_e, r_pso.grid_e);
fprintf('╚══════════════════════╩══════════╩══════════╩══════════╝\n\n');

%% =========================================================================
%  COMPARISON PLOTS
% =========================================================================

figure('Name','Method Comparison','Position',[50 50 1500 900]);

methods = {'NLP','MILP','PSO'};
results = {r_nlp, r_milp, r_pso};
costs   = [cost_nlp.total, cost_milp.total, cost_pso.total];
times   = [t_nlp, t_milp, t_pso];
colors  = {[0.2 0.6 0.8],[0.9 0.4 0.2],[0.3 0.7 0.3]};

% Subplot 1: Total cost comparison
subplot(2,3,1);
b = bar(costs);
b.FaceColor = 'flat';
b.CData = vertcat(colors{:});
set(gca,'XTickLabel', methods);
ylabel('Total Cost ($)');
title('Total Daily Cost');
grid on;
for i=1:3; text(i, costs(i)+5, sprintf('$%.0f',costs(i)),...
    'HorizontalAlignment','center','FontWeight','bold'); end

% Subplot 2: Solve time comparison
subplot(2,3,2);
b2 = bar(times);
b2.FaceColor = 'flat';
b2.CData = vertcat(colors{:});
set(gca,'XTickLabel', methods);
ylabel('Solve Time (s)');
title('Computation Time');
grid on;
for i=1:3; text(i, times(i)+0.02, sprintf('%.2fs',times(i)),...
    'HorizontalAlignment','center','FontWeight','bold'); end

% Subplot 3: Energy mix comparison
subplot(2,3,3);
energy_mix = zeros(3, 5);
for i = 1:3
    r = results{i};
    energy_mix(i,:) = [r.diesel_e, r.solar_e, r.wind_e, r.batt_dis_e, r.grid_e];
end
bar(energy_mix, 'stacked');
set(gca,'XTickLabel', methods);
ylabel('Energy (MWh)');
title('24-Hour Energy Mix');
legend('Diesel','Solar','Wind','Batt Dis','Grid','Location','nw');
grid on;

% Subplot 4: Power generation mix — overlay all three on same axes
subplot(2,3,4);
for i = 1:3
    r = results{i};
    total_gen = r.diesel + r.solar + r.wind + r.batt_dis + r.grid;
    plot(time, total_gen', 'Color', colors{i}, 'LineWidth', 2);
    hold on;
end
plot(time, load_profile, 'k--', 'LineWidth', 2);
xlabel('Hour of Day'); ylabel('Total Generation (MW)');
title('Total Generation vs Load');
legend('NLP','MILP','PSO','Load','Location','best');
xlim([1 24]); grid on;

% Subplot 5: Battery SOC comparison
subplot(2,3,5);
for i = 1:3
    r = results{i};
    plot(time, r.SOC*100, 'Color', colors{i}, 'LineWidth', 2);
    hold on;
end
yline(SOC_min*100,'r--','LineWidth',1.5);
yline(SOC_max*100,'r--','LineWidth',1.5);
xlabel('Hour of Day'); ylabel('SOC (%)');
title('Battery SOC Comparison');
legend('NLP','MILP','PSO','Min','Max','Location','best');
xlim([1 24]); ylim([0 100]); grid on;

% Subplot 6: Cost breakdown per method
subplot(2,3,6);
breakdown = zeros(3, 5);
for i = 1:3
    c = eval(['cost_' lower(methods{i})]);
    breakdown(i,:) = [c.diesel, c.solar, c.wind, c.batt, c.grid];
end
bar(breakdown, 'stacked');
set(gca,'XTickLabel', methods);
ylabel('Cost ($)');
title('Cost Breakdown by Method');
legend('Diesel','Solar','Wind','Battery','Grid','Location','nw');
grid on;

sgtitle('Hybrid Microgrid Optimization — NLP vs MILP vs PSO', ...
    'FontSize', 14, 'FontWeight', 'bold');

fprintf('\nComparison complete. Figures displayed.\n');

%% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function [A_soc, b_soc] = build_soc_constraints(hours, idx_batt_ch, idx_batt_dis, ...
    n_vars, eta_ch, eta_dis, E_batt_max, SOC_min, SOC_max, SOC_init)
    A_soc = zeros(2*hours, n_vars);
    b_soc = zeros(2*hours, 1);
    for h = 1:hours
        ru = 2*h-1; rl = 2*h;
        A_soc(ru, idx_batt_ch(1:h))  =  eta_ch / E_batt_max;
        A_soc(ru, idx_batt_dis(1:h)) = -1/(eta_dis*E_batt_max);
        b_soc(ru) = SOC_max - SOC_init;
        A_soc(rl, idx_batt_ch(1:h))  = -eta_ch / E_batt_max;
        A_soc(rl, idx_batt_dis(1:h)) =  1/(eta_dis*E_batt_max);
        b_soc(rl) = SOC_init - SOC_min;
    end
end

function [r, c] = extract_results(x, idx_d, idx_s, idx_w, idx_ch, idx_di, idx_g, ...
    hours, eta_ch, eta_dis, E_batt_max, SOC_init, load_profile, ...
    C_diesel, C_solar, C_wind, C_batt_wear, C_grid)
    r.diesel   = x(idx_d)';
    r.solar    = x(idx_s)';
    r.wind     = x(idx_w)';
    r.batt_ch  = x(idx_ch)';
    r.batt_dis = x(idx_di)';
    r.grid     = x(idx_g)';

    SOC = zeros(1, hours);
    for h = 1:hours
        prev = (h==1)*SOC_init + (h>1)*SOC(h-1);
        SOC(h) = prev + (eta_ch*r.batt_ch(h) - r.batt_dis(h)/eta_dis)/E_batt_max;
    end
    r.SOC = SOC;

    r.diesel_e  = sum(r.diesel);
    r.solar_e   = sum(r.solar);
    r.wind_e    = sum(r.wind);
    r.batt_dis_e= sum(r.batt_dis);
    r.batt_ch_e = sum(r.batt_ch);
    r.grid_e    = sum(r.grid);
    r.renew_e   = r.solar_e + r.wind_e;

    c.diesel = C_diesel    * r.diesel_e;
    c.solar  = C_solar     * r.solar_e;
    c.wind   = C_wind      * r.wind_e;
    c.batt   = C_batt_wear * sum(r.batt_ch + r.batt_dis);
    c.grid   = C_grid      * r.grid';
    c.total  = c.diesel + c.solar + c.wind + c.batt + c.grid;
end

function [f, A, b, Aeq, beq, lb, ub, intcon] = build_milp_problem(hours, ...
    load_profile, solar_profile, wind_profile, ...
    P_diesel_max, P_diesel_min, P_solar_max, P_wind_max, P_batt_max, P_grid_max, ...
    E_batt_max, SOC_min, SOC_max, SOC_init, eta_ch, eta_dis, ...
    C_diesel, C_solar, C_wind, C_batt_wear, C_grid, C_startup, C_shutdown)

    % Variable layout (same 6 continuous blocks as NLP + 4 binary blocks)
    % Continuous: diesel(1:24), solar(25:48), wind(49:72),
    %             ch(73:96), dis(97:120), grid(121:144)
    % Binary    : u_d(145:168), u_start(169:192), u_stop(193:216), u_ch(217:240)
    n_c = 6*hours; n_b = 4*hours; n_vars = n_c + n_b;

    idx_d  = 1:24;  idx_s  = 25:48;  idx_w  = 49:72;
    idx_ch = 73:96; idx_di = 97:120; idx_g  = 121:144;
    idx_ud = 145:168; idx_us = 169:192; idx_ust = 193:216; idx_uch = 217:240;
    intcon = [idx_ud, idx_us, idx_ust, idx_uch];

    f = zeros(n_vars, 1);
    f(idx_d) = C_diesel; f(idx_s) = C_solar; f(idx_w) = C_wind;
    f(idx_ch) = C_batt_wear; f(idx_di) = C_batt_wear;
    f(idx_g)  = C_grid';
    f(idx_us) = C_startup; f(idx_ust) = C_shutdown;

    lb = zeros(n_vars,1); ub = zeros(n_vars,1);
    ub(idx_d) = P_diesel_max;
    ub(idx_s) = P_solar_max * solar_profile';
    ub(idx_w) = P_wind_max  * wind_profile';
    ub(idx_ch) = P_batt_max; ub(idx_di) = P_batt_max;
    ub(idx_g) = P_grid_max;
    ub(idx_ud) = 1; ub(idx_us) = 1; ub(idx_ust) = 1; ub(idx_uch) = 1;

    A_list = {}; b_list = {};

    % SOC bounds
    A_soc = zeros(2*hours, n_vars); b_soc = zeros(2*hours,1);
    for h = 1:hours
        ru=2*h-1; rl=2*h;
        A_soc(ru,idx_ch(1:h))  =  eta_ch/E_batt_max;
        A_soc(ru,idx_di(1:h))  = -1/(eta_dis*E_batt_max);
        b_soc(ru) = SOC_max - SOC_init;
        A_soc(rl,idx_ch(1:h))  = -eta_ch/E_batt_max;
        A_soc(rl,idx_di(1:h))  =  1/(eta_dis*E_batt_max);
        b_soc(rl) = SOC_init - SOC_min;
    end
    A_list{end+1}=A_soc; b_list{end+1}=b_soc;

    % Diesel min/max
    A_dm=zeros(hours,n_vars); A_dM=zeros(hours,n_vars);
    for h=1:hours
        A_dm(h,idx_d(h))=-1; A_dm(h,idx_ud(h))= P_diesel_min;
        A_dM(h,idx_d(h))= 1; A_dM(h,idx_ud(h))=-P_diesel_max;
    end
    A_list{end+1}=A_dm; b_list{end+1}=zeros(hours,1);
    A_list{end+1}=A_dM; b_list{end+1}=zeros(hours,1);

    % Battery mutual exclusivity
    A_ch=zeros(hours,n_vars); A_di=zeros(hours,n_vars);
    for h=1:hours
        A_ch(h,idx_ch(h))= 1; A_ch(h,idx_uch(h))=-P_batt_max;
        A_di(h,idx_di(h))= 1; A_di(h,idx_uch(h))= P_batt_max;
    end
    A_list{end+1}=A_ch; b_list{end+1}=zeros(hours,1);
    A_list{end+1}=A_di; b_list{end+1}=P_batt_max*ones(hours,1);

    A = vertcat(A_list{:}); b = vertcat(b_list{:});

    % Equality: power balance + startup/shutdown
    Aeq_bal = zeros(hours, n_vars);
    for h=1:hours
        Aeq_bal(h,idx_d(h))=1; Aeq_bal(h,idx_s(h))=1; Aeq_bal(h,idx_w(h))=1;
        Aeq_bal(h,idx_ch(h))=-1; Aeq_bal(h,idx_di(h))=1; Aeq_bal(h,idx_g(h))=1;
    end
    A_su = zeros(hours,n_vars);
    for h=1:hours
        A_su(h,idx_us(h))=1; A_su(h,idx_ust(h))=-1; A_su(h,idx_ud(h))=-1;
        if h>1; A_su(h,idx_ud(h-1))=1; end
    end
    Aeq = [Aeq_bal; A_su];
    beq = [load_profile'; zeros(hours,1)];
end

function J = pso_obj(x, hours, idx_d, idx_s, idx_w, idx_ch, idx_di, idx_g, ...
    C_diesel, C_solar, C_wind, C_batt_wear, C_grid, load_profile, ...
    eta_ch, eta_dis, E_batt_max, SOC_init, SOC_min, SOC_max, pen_bal, pen_SOC)
    P_d=x(idx_d); P_s=x(idx_s); P_w=x(idx_w);
    P_ch=x(idx_ch); P_di=x(idx_di); P_g=x(idx_g);
    J = C_diesel*sum(P_d) + C_solar*sum(P_s) + C_wind*sum(P_w) + ...
        C_batt_wear*sum(P_ch+P_di) + C_grid*P_g(:);
    err = P_d+P_s+P_w+P_di-P_ch+P_g-load_profile';
    J = J + pen_bal*sum(err.^2);
    SOC=zeros(hours,1);
    for h=1:hours
        prev=(h==1)*SOC_init+(h>1)*SOC(h-1);
        SOC(h)=prev+(eta_ch*P_ch(h)-P_di(h)/eta_dis)/E_batt_max;
    end
    J=J+pen_SOC*sum(max(0,SOC-SOC_max).^2)+pen_SOC*sum(max(0,SOC_min-SOC).^2);
end
