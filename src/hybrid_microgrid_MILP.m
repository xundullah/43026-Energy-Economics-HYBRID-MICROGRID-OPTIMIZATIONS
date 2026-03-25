%% hybrid_microgrid_MILP.m
% Hybrid Microgrid 24-Hour Energy Management — Mixed Integer Linear Programming
%
% Solver  : intlinprog (MATLAB Optimization Toolbox)
% Method  : MILP — Mixed Integer Linear Programming
%
% Problem:
%   Minimise the total daily electricity cost for 10 residential houses
%   supplied by a diesel generator, solar PV, wind turbines, a battery
%   energy storage system (BESS), and a utility grid connection.
%
% Decision variables (24 hours × multiple per hour):
%
%   CONTINUOUS (all in MW unless noted):
%     P_diesel(t)   - Diesel output power
%     P_solar(t)    - Solar PV output power
%     P_wind(t)     - Wind turbine output power
%     P_batt_ch(t)  - Battery charging power
%     P_batt_dis(t) - Battery discharging power
%     P_grid(t)     - Grid import power  (>0 = buying)
%
%   BINARY:
%     u_diesel(t)   - 1 = diesel ON,  0 = diesel OFF
%     u_start(t)    - 1 = diesel starts at hour t
%     u_stop(t)     - 1 = diesel stops at hour t
%     u_ch(t)       - 1 = battery charging mode
%     u_sell(t)     - 1 = selling power to grid  (not used in this config)
%
% Total variables per hour: 6 continuous + 4 binary = 10
% Total variables          : 10 × 24 = 240
%
% Key advantages over NLP:
%   - Guaranteed global optimum (branch-and-bound)
%   - Mutual-exclusivity of charge/discharge enforced by binary variables
%   - Diesel startup/shutdown costs included
%
% Author  : xundullah
% Created : 2024
% =========================================================================

clear; clc; close all;

%% =========================================================================
%  1. SYSTEM PARAMETERS
% =========================================================================

hours      = 24;
num_houses = 10;

% Component capacities [MW / MWh]
P_diesel_max = 20;
P_diesel_min = 2;           % Minimum stable generation when diesel is ON
P_solar_max  = 5;
P_wind_max   = 8;
P_batt_max   = 10;          % Max charge / discharge power [MW]
E_batt_max   = 40;          % BESS energy capacity [MWh]
P_grid_max   = 15;

% Battery parameters
SOC_min  = 0.20;
SOC_max  = 0.90;
SOC_init = 0.50;
eta_ch   = 0.95;
eta_dis  = 0.95;

% Cost parameters [$/MWh] or [$/event]
C_diesel    = 80;
C_solar     = 5;
C_wind      = 10;
C_batt_wear = 15;
C_grid_norm = 60;
C_grid_peak = 150;
C_startup   = 50;           % Diesel startup cost [$]
C_shutdown  = 20;           % Diesel shutdown cost [$]

%% =========================================================================
%  2. TIME-VARYING INPUT DATA
% =========================================================================

time = 1:hours;

% Peak hours: 7–9 am and 6–10 pm
is_peak        = zeros(1, hours);
is_peak(7:9)   = 1;
is_peak(18:22) = 1;

% Time-of-use price [$/MWh]
C_grid              = C_grid_norm * ones(1, hours);
C_grid(is_peak==1)  = C_grid_peak;

% Solar irradiance profile (normalised 0–1); zero at night
solar_profile = [0   0   0   0   0   0.1 0.3 0.6 0.8 0.95 1.0  1.0 ...
                 0.95 0.85 0.7 0.5 0.3 0.1 0   0   0   0   0   0];

% Wind speed [m/s]
wind_speed = [8 9 10 11 10 9 7 6 5 4 5 6 ...
              7 8  9 10 11 12 11 10 9 8 7 7];

% Wind power fraction (simplified power curve)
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

% Residential load [MW]
load_profile = 5 * [0.6 0.5 0.5 0.5 0.6 0.8 1.2 1.4 1.3 1.0 ...
                    0.9 0.9 1.0 0.9 0.9 1.0 1.2 1.5 1.6 1.5 ...
                    1.3 1.1 0.9 0.7];

%% =========================================================================
%  3. VARIABLE LAYOUT
%
%  Flat vector x of length 240, structured as blocks of 24:
%    Block 1  (1:24)   — P_diesel
%    Block 2  (25:48)  — P_solar
%    Block 3  (49:72)  — P_wind
%    Block 4  (73:96)  — P_batt_ch
%    Block 5  (97:120) — P_batt_dis
%    Block 6  (121:144)— P_grid
%    Block 7  (145:168)— u_diesel  [BINARY]
%    Block 8  (169:192)— u_start   [BINARY]
%    Block 9  (193:216)— u_stop    [BINARY]
%    Block 10 (217:240)— u_ch      [BINARY]  1=charging, 0=discharging
% =========================================================================

n_cont  = 6 * hours;        % 144 continuous variables
n_bin   = 4 * hours;        % 96  binary variables
n_vars  = n_cont + n_bin;   % 240 total

idx_diesel   = 1:24;
idx_solar    = 25:48;
idx_wind     = 49:72;
idx_batt_ch  = 73:96;
idx_batt_dis = 97:120;
idx_grid     = 121:144;
idx_u_diesel = 145:168;     % BINARY: diesel ON/OFF
idx_u_start  = 169:192;     % BINARY: diesel startup
idx_u_stop   = 193:216;     % BINARY: diesel shutdown
idx_u_ch     = 217:240;     % BINARY: battery charge mode

% Index of integer variables (1-based)
intcon = [idx_u_diesel, idx_u_start, idx_u_stop, idx_u_ch];

%% =========================================================================
%  4. OBJECTIVE FUNCTION VECTOR (linear: f' * x)
% =========================================================================

f          = zeros(n_vars, 1);
f(idx_diesel)   = C_diesel;
f(idx_solar)    = C_solar;
f(idx_wind)     = C_wind;
f(idx_batt_ch)  = C_batt_wear;
f(idx_batt_dis) = C_batt_wear;
f(idx_grid)     = C_grid';          % Time-varying grid price
f(idx_u_start)  = C_startup;        % Diesel startup cost
f(idx_u_stop)   = C_shutdown;       % Diesel shutdown cost

%% =========================================================================
%  5. BOUNDS
% =========================================================================

lb = zeros(n_vars, 1);
ub = zeros(n_vars, 1);

ub(idx_diesel)   = P_diesel_max;
ub(idx_solar)    = P_solar_max  * solar_profile';
ub(idx_wind)     = P_wind_max   * wind_profile';
ub(idx_batt_ch)  = P_batt_max;
ub(idx_batt_dis) = P_batt_max;
ub(idx_grid)     = P_grid_max;
ub(idx_u_diesel) = 1;               % Binary [0,1]
ub(idx_u_start)  = 1;
ub(idx_u_stop)   = 1;
ub(idx_u_ch)     = 1;

%% =========================================================================
%  6. CONSTRAINTS
%
%  We collect all inequality constraints into A_ineq·x ≤ b_ineq
%  and all equality constraints into Aeq·x = beq.
% =========================================================================

A_list  = {};
b_list  = {};
Aeq_list = {};
beq_list = {};

% -------------------------------------------------------------------------
% 6a. Power balance equality (24 equations)
%     P_diesel + P_solar + P_wind + P_batt_dis - P_batt_ch + P_grid = Load
% -------------------------------------------------------------------------
Aeq_bal = zeros(hours, n_vars);
beq_bal = load_profile';
for h = 1:hours
    Aeq_bal(h, idx_diesel(h))   =  1;
    Aeq_bal(h, idx_solar(h))    =  1;
    Aeq_bal(h, idx_wind(h))     =  1;
    Aeq_bal(h, idx_batt_ch(h))  = -1;
    Aeq_bal(h, idx_batt_dis(h)) =  1;
    Aeq_bal(h, idx_grid(h))     =  1;
end
Aeq_list{end+1} = Aeq_bal;
beq_list{end+1} = beq_bal;

% -------------------------------------------------------------------------
% 6b. Battery SOC bounds (48 inequalities)
%     SOC(h) = SOC_init + Σ_{t=1}^h [η_ch·P_ch(t) - P_dis(t)/η_dis] / E_max
% -------------------------------------------------------------------------
A_soc = zeros(2*hours, n_vars);
b_soc = zeros(2*hours, 1);
for h = 1:hours
    ru = 2*h-1;  rl = 2*h;
    % SOC(h) ≤ SOC_max
    A_soc(ru, idx_batt_ch(1:h))  =  eta_ch / E_batt_max;
    A_soc(ru, idx_batt_dis(1:h)) = -1 / (eta_dis * E_batt_max);
    b_soc(ru) = SOC_max - SOC_init;
    % SOC(h) ≥ SOC_min
    A_soc(rl, idx_batt_ch(1:h))  = -eta_ch / E_batt_max;
    A_soc(rl, idx_batt_dis(1:h)) =  1 / (eta_dis * E_batt_max);
    b_soc(rl) = SOC_init - SOC_min;
end
A_list{end+1} = A_soc;
b_list{end+1} = b_soc;

% -------------------------------------------------------------------------
% 6c. Diesel minimum stable generation
%     P_diesel(t) ≥ P_diesel_min · u_diesel(t)
%     → -P_diesel(t) + P_diesel_min·u_diesel(t) ≤ 0
% -------------------------------------------------------------------------
A_dmin = zeros(hours, n_vars);
for h = 1:hours
    A_dmin(h, idx_diesel(h))   = -1;
    A_dmin(h, idx_u_diesel(h)) =  P_diesel_min;
end
A_list{end+1} = A_dmin;
b_list{end+1} = zeros(hours, 1);

% -------------------------------------------------------------------------
% 6d. Diesel maximum generation
%     P_diesel(t) ≤ P_diesel_max · u_diesel(t)
%     → P_diesel(t) - P_diesel_max·u_diesel(t) ≤ 0
% -------------------------------------------------------------------------
A_dmax = zeros(hours, n_vars);
for h = 1:hours
    A_dmax(h, idx_diesel(h))   =  1;
    A_dmax(h, idx_u_diesel(h)) = -P_diesel_max;
end
A_list{end+1} = A_dmax;
b_list{end+1} = zeros(hours, 1);

% -------------------------------------------------------------------------
% 6e. Startup / shutdown logic
%     u_diesel(t) - u_diesel(t-1) = u_start(t) - u_stop(t)
%     → expressed as two inequalities to keep it linear:
%       u_start(t) - u_stop(t) - u_diesel(t) + u_diesel(t-1) = 0
% -------------------------------------------------------------------------
A_su_sd = zeros(hours, n_vars);
b_su_sd = zeros(hours, 1);
for h = 1:hours
    A_su_sd(h, idx_u_start(h)) =  1;
    A_su_sd(h, idx_u_stop(h))  = -1;
    A_su_sd(h, idx_u_diesel(h))= -1;
    if h > 1
        A_su_sd(h, idx_u_diesel(h-1)) = 1;
    end
    % For h=1: assume diesel was OFF at t=0, so u_diesel(0)=0
end
Aeq_list{end+1} = A_su_sd;
beq_list{end+1} = b_su_sd;

% -------------------------------------------------------------------------
% 6f. Battery mutual exclusivity: cannot charge AND discharge simultaneously
%     P_batt_ch(t)  ≤ P_batt_max · u_ch(t)
%     P_batt_dis(t) ≤ P_batt_max · (1 - u_ch(t))
% -------------------------------------------------------------------------
A_ch  = zeros(hours, n_vars);
A_dis = zeros(hours, n_vars);
for h = 1:hours
    % P_batt_ch(t) ≤ P_batt_max · u_ch(t)
    A_ch(h, idx_batt_ch(h))  =  1;
    A_ch(h, idx_u_ch(h))     = -P_batt_max;
    % P_batt_dis(t) ≤ P_batt_max · (1 - u_ch(t))
    A_dis(h, idx_batt_dis(h)) =  1;
    A_dis(h, idx_u_ch(h))     =  P_batt_max;
end
b_ch  = zeros(hours, 1);
b_dis = P_batt_max * ones(hours, 1);
A_list{end+1} = A_ch;   b_list{end+1} = b_ch;
A_list{end+1} = A_dis;  b_list{end+1} = b_dis;

% -------------------------------------------------------------------------
% 6g. Grid import only (no export in this configuration)
%     P_grid(t) ≥ 0  — already ensured by lower bound lb(idx_grid)=0
% -------------------------------------------------------------------------

% Assemble final constraint matrices
A_ineq = vertcat(A_list{:});
b_ineq = vertcat(b_list{:});
Aeq    = vertcat(Aeq_list{:});
beq    = vertcat(beq_list{:});

%% =========================================================================
%  7. SOLVE
% =========================================================================

opts = optimoptions('intlinprog', ...
    'Display',              'iter', ...
    'MaxTime',              300, ...
    'RelativeGapTolerance', 1e-4);

fprintf('\n=== MILP (intlinprog) optimisation started ===\n');
tic;
[x_opt, fval, exitflag, output] = intlinprog(f, intcon, ...
    A_ineq, b_ineq, Aeq, beq, lb, ub, opts);
t_solve = toc;

if isempty(x_opt)
    error('intlinprog returned no solution. Exit flag: %d', exitflag);
end

fprintf('Exit flag   : %d\n', exitflag);
fprintf('Solve time  : %.2f s\n', t_solve);

%% =========================================================================
%  8. EXTRACT RESULTS
% =========================================================================

P_diesel_opt   = x_opt(idx_diesel);
P_solar_opt    = x_opt(idx_solar);
P_wind_opt     = x_opt(idx_wind);
P_batt_ch_opt  = x_opt(idx_batt_ch);
P_batt_dis_opt = x_opt(idx_batt_dis);
P_grid_opt     = x_opt(idx_grid);
u_diesel_opt   = round(x_opt(idx_u_diesel));
u_start_opt    = round(x_opt(idx_u_start));
u_stop_opt     = round(x_opt(idx_u_stop));
u_ch_opt       = round(x_opt(idx_u_ch));

P_batt_net = P_batt_dis_opt - P_batt_ch_opt;

% Reconstruct SOC
SOC = zeros(1, hours);
for h = 1:hours
    prev = (h==1)*SOC_init + (h>1)*SOC(h-1);
    SOC(h) = prev + (eta_ch*P_batt_ch_opt(h) - P_batt_dis_opt(h)/eta_dis)/E_batt_max;
end

%% =========================================================================
%  9. COST ANALYSIS
% =========================================================================

cost_diesel   = C_diesel    * sum(P_diesel_opt);
cost_solar    = C_solar     * sum(P_solar_opt);
cost_wind     = C_wind      * sum(P_wind_opt);
cost_batt     = C_batt_wear * sum(P_batt_ch_opt + P_batt_dis_opt);
cost_grid     = C_grid      * P_grid_opt;
cost_start    = C_startup   * sum(u_start_opt);
cost_stop     = C_shutdown  * sum(u_stop_opt);
total_cost    = cost_diesel + cost_solar + cost_wind + cost_batt + ...
                cost_grid + cost_start + cost_stop;

fprintf('\n========== MILP OPTIMISATION RESULTS ==========\n');
fprintf('Total daily cost : $%.2f\n', total_cost);
fprintf('\nCost breakdown:\n');
fprintf('  Diesel    : $%8.2f  (%5.1f%%)\n', cost_diesel, 100*cost_diesel/total_cost);
fprintf('  Solar     : $%8.2f  (%5.1f%%)\n', cost_solar,  100*cost_solar /total_cost);
fprintf('  Wind      : $%8.2f  (%5.1f%%)\n', cost_wind,   100*cost_wind  /total_cost);
fprintf('  Battery   : $%8.2f  (%5.1f%%)\n', cost_batt,   100*cost_batt  /total_cost);
fprintf('  Grid      : $%8.2f  (%5.1f%%)\n', cost_grid,   100*cost_grid  /total_cost);
fprintf('  Startup   : $%8.2f  (%5.1f%%)\n', cost_start,  100*cost_start /total_cost);
fprintf('  Shutdown  : $%8.2f  (%5.1f%%)\n', cost_stop,   100*cost_stop  /total_cost);

fprintf('\nDiesel unit commitment:\n');
fprintf('  ON  hours : %d\n', sum(u_diesel_opt));
fprintf('  Startups  : %d\n', sum(u_start_opt));
fprintf('  Shutdowns : %d\n', sum(u_stop_opt));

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
%  10. HOURLY SCHEDULE TABLE
% =========================================================================

fprintf('\n========== HOURLY SCHEDULE ==========\n');
fprintf('Hour | Diesel |u_d| Solar | Wind | BattNet | Grid  | Load  | SOC   | Price\n');
fprintf('     |  (MW)  |   | (MW)  | (MW) |  (MW)   | (MW)  | (MW)  |  (%%)  |($/MWh)\n');
fprintf('-----|--------|---|-------|------|---------|-------|-------|-------|-------\n');
for h = 1:hours
    fprintf('%4d | %6.2f | %d | %5.2f | %4.2f | %7.2f | %5.2f | %5.2f | %5.1f | %6.0f\n', ...
        h, P_diesel_opt(h), u_diesel_opt(h), P_solar_opt(h), P_wind_opt(h), ...
        P_batt_net(h), P_grid_opt(h), load_profile(h), SOC(h)*100, C_grid(h));
end

%% =========================================================================
%  11. PLOTS
% =========================================================================

figure('Name','MILP Results','Position',[80 80 1400 900]);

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

% -- Subplot 2: Diesel unit commitment --
subplot(2,3,2);
yyaxis left;
stairs([time time(end)+1]-0.5, [u_diesel_opt; u_diesel_opt(end)]', ...
    'b-', 'LineWidth', 2);
ylabel('Diesel Status (1=ON)');
ylim([-0.1 1.5]);
yyaxis right;
bar(time, P_diesel_opt, 'FaceColor', [0.85 0.5 0.2], 'FaceAlpha', 0.7);
ylabel('Diesel Power (MW)');
xlabel('Hour of Day');
title('Diesel Unit Commitment');
xlim([0.5 24.5]); grid on;

% -- Subplot 3: Battery SOC --
subplot(2,3,3);
plot(time, SOC*100, 'b-o', 'LineWidth', 2, 'MarkerSize', 4);
hold on;
yline(SOC_min*100,'r--','LineWidth',1.5);
yline(SOC_max*100,'r--','LineWidth',1.5);
fill([time fliplr(time)],[SOC_min*100*ones(1,24) SOC_max*100*ones(1,24)], ...
    'g','FaceAlpha',0.1,'EdgeColor','none');
xlabel('Hour of Day'); ylabel('SOC (%)');
title('Battery State of Charge');
legend('SOC','Min/Max Limits','Location','best');
xlim([1 24]); ylim([0 100]); grid on;

% -- Subplot 4: Grid usage vs price --
subplot(2,3,4);
yyaxis left;
bar(time, P_grid_opt, 'FaceColor',[0.3 0.6 0.9]);
ylabel('Grid Power (MW)');
yyaxis right;
stairs(time, C_grid, 'r-', 'LineWidth', 2);
ylabel('Price ($/MWh)');
xlabel('Hour of Day');
title('Grid Usage vs Price');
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

sgtitle(sprintf('Hybrid Microgrid — MILP (intlinprog)  |  Total Cost: $%.2f  |  Solve: %.1f s', ...
    total_cost, t_solve), 'FontSize', 13, 'FontWeight', 'bold');
