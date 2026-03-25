%% hybrid_microgrid_NLP.m
% Hybrid Microgrid 24-Hour Energy Management — Nonlinear Programming (NLP)
%
% Solver  : fmincon (interior-point algorithm)
% Toolbox : MATLAB Optimization Toolbox
%
% Problem:
%   Minimise the total daily electricity cost for 10 residential houses
%   supplied by a diesel generator, solar PV, wind turbines, a battery
%   energy storage system (BESS), and a utility grid connection.
%
% Decision variables (all continuous, 6 × 24 = 144 total):
%   P_diesel(t)   - Diesel output power [MW]
%   P_solar(t)    - Solar PV output power [MW]
%   P_wind(t)     - Wind turbine output power [MW]
%   P_batt_ch(t)  - Battery charging power [MW]
%   P_batt_dis(t) - Battery discharging power [MW]
%   P_grid(t)     - Grid import power [MW]  (positive = buying)
%
% Author  : xundullah
% Created : 2024
% =========================================================================

clear; clc; close all;

%% =========================================================================
%  1. SYSTEM PARAMETERS
% =========================================================================

hours       = 24;           % Scheduling horizon
num_houses  = 10;           % Number of residential houses

% --- Component capacities [MW / MWh] ---
P_diesel_max  = 20;         % Diesel generator maximum output [MW]
P_solar_max   = 5;          % Solar PV maximum output [MW]
P_wind_max    = 8;          % Wind turbine maximum output [MW]
P_batt_max    = 10;         % BESS maximum charge/discharge power [MW]
E_batt_max    = 40;         % BESS energy capacity [MWh]
P_grid_max    = 15;         % Grid connection limit [MW]

% --- Battery parameters ---
SOC_min     = 0.20;         % Minimum state of charge (20 %)
SOC_max     = 0.90;         % Maximum state of charge (90 %)
SOC_init    = 0.50;         % Initial SOC (50 %)
eta_ch      = 0.95;         % Charging efficiency
eta_dis     = 0.95;         % Discharging efficiency

% --- Cost parameters [$/MWh] ---
C_diesel    = 80;
C_solar     = 5;
C_wind      = 10;
C_batt_wear = 15;           % Battery degradation cost per MWh cycled
C_grid_norm = 60;           % Grid price during off-peak hours
C_grid_peak = 150;          % Grid price during peak hours

%% =========================================================================
%  2. TIME-VARYING INPUT DATA
% =========================================================================

time = 1:hours;

% Peak hours: 7–9 am (hours 7,8,9) and 6–10 pm (hours 18–22)
is_peak          = zeros(1, hours);
is_peak(7:9)     = 1;
is_peak(18:22)   = 1;

% Time-of-use electricity price [$/MWh]
C_grid           = C_grid_norm * ones(1, hours);
C_grid(is_peak == 1) = C_grid_peak;

% Solar irradiance profile (normalised 0–1); zero at night
solar_profile = [0   0   0   0   0   0.1 0.3 0.6 0.8 0.95 1.0  1.0 ...
                 0.95 0.85 0.7 0.5 0.3 0.1 0   0   0   0   0   0];

% Wind speed [m/s] — typical diurnal pattern
wind_speed = [8 9 10 11 10 9 7 6 5 4 5 6 ...
              7 8  9 10 11 12 11 10 9 8 7 7];

% Wind power fraction using a simplified power curve
%   cut-in  = 3 m/s
%   rated   = 12 m/s  (linear region between cut-in and rated)
%   cut-out = 25 m/s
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

% Residential load profile [MW]  (base ≈ 0.5 MW per house × 10 houses)
load_profile = 5 * [0.6 0.5 0.5 0.5 0.6 0.8 1.2 1.4 1.3 1.0 ...
                    0.9 0.9 1.0 0.9 0.9 1.0 1.2 1.5 1.6 1.5 ...
                    1.3 1.1 0.9 0.7];

%% =========================================================================
%  3. DECISION-VARIABLE LAYOUT
% =========================================================================

% Indices into the flat decision vector x (length = 144)
idx_diesel   = 1:24;
idx_solar    = 25:48;
idx_wind     = 49:72;
idx_batt_ch  = 73:96;
idx_batt_dis = 97:120;
idx_grid     = 121:144;

n_vars = 144;

%% =========================================================================
%  4. BOUNDS
% =========================================================================

lb = zeros(n_vars, 1);
ub = zeros(n_vars, 1);

ub(idx_diesel)   = P_diesel_max;
ub(idx_solar)    = P_solar_max  * solar_profile';   % Zero at night
ub(idx_wind)     = P_wind_max   * wind_profile';    % Zero at low/high wind
ub(idx_batt_ch)  = P_batt_max;
ub(idx_batt_dis) = P_batt_max;
ub(idx_grid)     = P_grid_max;

%% =========================================================================
%  5. EQUALITY CONSTRAINTS — power balance at each hour
%     P_diesel + P_solar + P_wind + P_dis - P_ch + P_grid = Load
% =========================================================================

Aeq  = zeros(hours, n_vars);
beq  = load_profile';

for h = 1:hours
    Aeq(h, idx_diesel(h))   =  1;
    Aeq(h, idx_solar(h))    =  1;
    Aeq(h, idx_wind(h))     =  1;
    Aeq(h, idx_batt_ch(h))  = -1;
    Aeq(h, idx_batt_dis(h)) =  1;
    Aeq(h, idx_grid(h))     =  1;
end

%% =========================================================================
%  6. INEQUALITY CONSTRAINTS — battery SOC bounds
%
%  SOC(h) = SOC_init + Σ_{t=1}^{h} [η_ch·P_ch(t) - P_dis(t)/η_dis] / E_max
%
%  SOC(h) ≤ SOC_max  →   cumulative charge ≤ (SOC_max - SOC_init)·E_max
%  SOC(h) ≥ SOC_min  →  -cumulative charge ≤ -(SOC_min - SOC_init)·E_max
% =========================================================================

A_ineq = zeros(2 * hours, n_vars);
b_ineq = zeros(2 * hours, 1);

for h = 1:hours
    row_up  = 2*h - 1;
    row_lo  = 2*h;

    % SOC(h) ≤ SOC_max
    A_ineq(row_up, idx_batt_ch(1:h))  =  eta_ch  / E_batt_max;
    A_ineq(row_up, idx_batt_dis(1:h)) = -1 / (eta_dis * E_batt_max);
    b_ineq(row_up) = SOC_max - SOC_init;

    % SOC(h) ≥ SOC_min  (multiply through by -1)
    A_ineq(row_lo, idx_batt_ch(1:h))  = -eta_ch  / E_batt_max;
    A_ineq(row_lo, idx_batt_dis(1:h)) =  1 / (eta_dis * E_batt_max);
    b_ineq(row_lo) = SOC_init - SOC_min;
end

%% =========================================================================
%  7. OBJECTIVE FUNCTION
%     Total cost = diesel + solar O&M + wind O&M + battery wear + grid
%     Peak-hour grid usage is penalised by its higher tariff (already in
%     C_grid vector — no separate penalty term needed).
% =========================================================================

cost_fn = @(x) ...
    C_diesel    * sum(x(idx_diesel))   + ...
    C_solar     * sum(x(idx_solar))    + ...
    C_wind      * sum(x(idx_wind))     + ...
    C_batt_wear * sum(x(idx_batt_ch) + x(idx_batt_dis)) + ...
    C_grid'     * x(idx_grid);

%% =========================================================================
%  8. SOLVE
% =========================================================================

x0 = zeros(n_vars, 1);   % Initial guess — all zeros (feasible after fmincon)

opts = optimoptions('fmincon', ...
    'Display',             'iter-detailed', ...
    'Algorithm',           'interior-point', ...
    'MaxIterations',       2000, ...
    'OptimalityTolerance', 1e-7, ...
    'ConstraintTolerance', 1e-6);

fprintf('\n=== NLP (fmincon) optimisation started ===\n');
tic;
[x_opt, fval, exitflag, output] = fmincon(cost_fn, x0, ...
    A_ineq, b_ineq, Aeq, beq, lb, ub, [], opts);
t_solve = toc;

fprintf('Exit flag     : %d\n', exitflag);
fprintf('Iterations    : %d\n', output.iterations);
fprintf('Solve time    : %.2f s\n', t_solve);

%% =========================================================================
%  9. EXTRACT RESULTS
% =========================================================================

P_diesel_opt   = x_opt(idx_diesel);
P_solar_opt    = x_opt(idx_solar);
P_wind_opt     = x_opt(idx_wind);
P_batt_ch_opt  = x_opt(idx_batt_ch);
P_batt_dis_opt = x_opt(idx_batt_dis);
P_grid_opt     = x_opt(idx_grid);

% Battery net power (positive = discharging)
P_batt_net = P_batt_dis_opt - P_batt_ch_opt;

% Reconstruct SOC trajectory
SOC = zeros(1, hours);
for h = 1:hours
    prev = (h == 1) * SOC_init + (h > 1) * SOC(h-1);
    SOC(h) = prev + (eta_ch * P_batt_ch_opt(h) - P_batt_dis_opt(h)/eta_dis) / E_batt_max;
end

%% =========================================================================
%  10. COST ANALYSIS
% =========================================================================

cost_diesel  = C_diesel    * sum(P_diesel_opt);
cost_solar   = C_solar     * sum(P_solar_opt);
cost_wind    = C_wind      * sum(P_wind_opt);
cost_batt    = C_batt_wear * sum(P_batt_ch_opt + P_batt_dis_opt);
cost_grid    = C_grid      * P_grid_opt;
total_cost   = cost_diesel + cost_solar + cost_wind + cost_batt + cost_grid;

fprintf('\n========== NLP OPTIMISATION RESULTS ==========\n');
fprintf('Total daily cost : $%.2f\n', total_cost);
fprintf('\nCost breakdown:\n');
fprintf('  Diesel  : $%8.2f  (%5.1f%%)\n', cost_diesel,  100*cost_diesel /total_cost);
fprintf('  Solar   : $%8.2f  (%5.1f%%)\n', cost_solar,   100*cost_solar  /total_cost);
fprintf('  Wind    : $%8.2f  (%5.1f%%)\n', cost_wind,    100*cost_wind   /total_cost);
fprintf('  Battery : $%8.2f  (%5.1f%%)\n', cost_batt,    100*cost_batt   /total_cost);
fprintf('  Grid    : $%8.2f  (%5.1f%%)\n', cost_grid,    100*cost_grid   /total_cost);

fprintf('\nEnergy summary [MWh]:\n');
fprintf('  Total load           : %6.2f MWh\n', sum(load_profile));
fprintf('  Diesel generation    : %6.2f MWh\n', sum(P_diesel_opt));
fprintf('  Solar generation     : %6.2f MWh\n', sum(P_solar_opt));
fprintf('  Wind generation      : %6.2f MWh\n', sum(P_wind_opt));
fprintf('  Grid import          : %6.2f MWh\n', sum(P_grid_opt));
fprintf('  Battery charged      : %6.2f MWh\n', sum(P_batt_ch_opt));
fprintf('  Battery discharged   : %6.2f MWh\n', sum(P_batt_dis_opt));
fprintf('  Renewable fraction   : %5.1f%%\n',   ...
    100*(sum(P_solar_opt)+sum(P_wind_opt))/sum(load_profile));

%% =========================================================================
%  11. HOURLY SCHEDULE TABLE
% =========================================================================

fprintf('\n========== HOURLY SCHEDULE ==========\n');
fprintf('Hour | Diesel | Solar | Wind | BattNet | Grid  | Load  | SOC   | Price\n');
fprintf('     |  (MW)  | (MW)  | (MW) |  (MW)   | (MW)  | (MW)  |  (%%)  |($/MWh)\n');
fprintf('-----|--------|-------|------|---------|-------|-------|-------|-------\n');
for h = 1:hours
    fprintf('%4d | %6.2f | %5.2f | %4.2f | %7.2f | %5.2f | %5.2f | %5.1f | %6.0f\n', ...
        h, P_diesel_opt(h), P_solar_opt(h), P_wind_opt(h), ...
        P_batt_net(h), P_grid_opt(h), load_profile(h), SOC(h)*100, C_grid(h));
end

%% =========================================================================
%  12. PLOTS
% =========================================================================

figure('Name','NLP Results','Position',[60 60 1400 900]);

% -- Subplot 1: Power generation mix --
subplot(2,3,1);
area_data = [P_diesel_opt', P_solar_opt', P_wind_opt', P_batt_dis_opt', P_grid_opt'];
area(time, area_data);
hold on;
plot(time, load_profile, 'k-', 'LineWidth', 2.5);
plot(time, P_batt_ch_opt, 'r--', 'LineWidth', 2);
for h = find(is_peak); xline(h,'--','Color',[0.8 0.2 0.2],'Alpha',0.3); end
xlabel('Hour of Day'); ylabel('Power (MW)');
title('Power Generation Mix');
legend('Diesel','Solar','Wind','Batt Dis','Grid','Load','Batt Ch','Location','nw');
xlim([1 24]); grid on;

% -- Subplot 2: Battery SOC --
subplot(2,3,2);
plot(time, SOC*100, 'b-o', 'LineWidth', 2, 'MarkerSize', 4);
hold on;
yline(SOC_min*100, 'r--', 'LineWidth', 1.5);
yline(SOC_max*100, 'r--', 'LineWidth', 1.5);
fill([time fliplr(time)],[SOC_min*100*ones(1,24) SOC_max*100*ones(1,24)], ...
    'g','FaceAlpha',0.1,'EdgeColor','none');
xlabel('Hour of Day'); ylabel('SOC (%)');
title('Battery State of Charge');
legend('SOC','Min/Max Limits','Location','best');
xlim([1 24]); ylim([0 100]); grid on;

% -- Subplot 3: Grid usage vs price --
subplot(2,3,3);
yyaxis left;
bar(time, P_grid_opt, 'FaceColor',[0.3 0.6 0.9]);
ylabel('Grid Power (MW)');
yyaxis right;
stairs(time, C_grid, 'r-', 'LineWidth', 2);
ylabel('Price ($/MWh)');
xlabel('Hour of Day');
title('Grid Usage vs Price');
legend('Grid Power','Grid Price','Location','n');
xlim([0.5 24.5]); grid on;

% -- Subplot 4: Renewable available vs used --
subplot(2,3,4);
avail = [P_solar_max*solar_profile; P_wind_max*wind_profile]';
used  = [P_solar_opt, P_wind_opt];
bar(time, [avail, used], 'grouped');
xlabel('Hour of Day'); ylabel('Power (MW)');
title('Renewable: Available vs Used');
legend('Solar Avail','Wind Avail','Solar Used','Wind Used','Location','nw');
xlim([0.5 24.5]); grid on;

% -- Subplot 5: Hourly cost breakdown --
subplot(2,3,5);
hcosts = [C_diesel*P_diesel_opt', C_solar*P_solar_opt', C_wind*P_wind_opt', ...
          C_batt_wear*(P_batt_ch_opt+P_batt_dis_opt)', (C_grid.*P_grid_opt')'];
bar(time, hcosts, 'stacked');
xlabel('Hour of Day'); ylabel('Cost ($)');
title('Hourly Cost Breakdown');
legend('Diesel','Solar','Wind','Battery','Grid','Location','nw');
xlim([0.5 24.5]); grid on;

% -- Subplot 6: Load with peak-hour highlight --
subplot(2,3,6);
b = bar(time, load_profile);
b.FaceColor = 'flat';
cdata = repmat([0.3 0.7 0.3], hours, 1);
cdata(is_peak==1,:) = repmat([0.9 0.3 0.3], sum(is_peak), 1);
b.CData = cdata;
xlabel('Hour of Day'); ylabel('Load (MW)');
title('Load Profile  (Red = Peak)');
xlim([0.5 24.5]); grid on;

sgtitle(sprintf('Hybrid Microgrid — NLP (fmincon)  |  Total Cost: $%.2f  |  Solve: %.1f s', ...
    total_cost, t_solve), 'FontSize', 13, 'FontWeight', 'bold');
