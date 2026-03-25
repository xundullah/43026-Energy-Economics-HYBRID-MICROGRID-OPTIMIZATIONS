# NLP Method — Nonlinear Programming Explanation

## Overview

The **NLP (Nonlinear Programming)** approach uses MATLAB's `fmincon` solver with the **interior-point algorithm** to find the optimal hourly dispatch schedule for the hybrid microgrid.

---

## Algorithm Theory

Nonlinear Programming seeks to minimise (or maximise) an objective function subject to equality and inequality constraints, where either the objective or the constraints (or both) may be nonlinear.

The general form is:

```
min   f(x)
s.t.  c(x)  ≤ 0          (nonlinear inequality constraints)
      ceq(x) = 0          (nonlinear equality constraints)
      A·x   ≤ b           (linear inequality constraints)
      Aeq·x  = beq        (linear equality constraints)
      lb ≤ x ≤ ub         (variable bounds)
```

The **interior-point method** (also called barrier method):
1. Adds a logarithmic barrier term to prevent variables from hitting their bounds.
2. Solves a sequence of barrier sub-problems as the barrier parameter → 0.
3. Converges to a **local optimum** (which may or may not be global).

---

## Mathematical Formulation

### Objective Function

```
min  Σ_{t=1}^{24} [ C_d · P_diesel(t)
                  + C_s · P_solar(t)
                  + C_w · P_wind(t)
                  + C_b · (P_ch(t) + P_dis(t))
                  + C_grid(t) · P_grid(t) ]
```

| Symbol | Description | Value |
|--------|-------------|-------|
| `C_d` | Diesel cost | $80/MWh |
| `C_s` | Solar O&M | $5/MWh |
| `C_w` | Wind O&M | $10/MWh |
| `C_b` | Battery wear | $15/MWh |
| `C_grid(t)` | Grid tariff (TOU) | $60/$150 per MWh |

### Constraints

**Power Balance (equality):**
```
P_diesel(t) + P_solar(t) + P_wind(t) + P_dis(t) - P_ch(t) + P_grid(t) = Load(t)
```

**Battery SOC dynamics (inequality — reformulated as linear cumulative sum):**
```
SOC(t) = SOC_0 + Σ_{τ=1}^{t} [ η_ch·P_ch(τ) - P_dis(τ)/η_dis ] / E_max
SOC_min ≤ SOC(t) ≤ SOC_max    ∀ t
```

**Variable bounds:**
```
0 ≤ P_diesel(t) ≤ 20 MW
0 ≤ P_solar(t)  ≤ 5·solar_profile(t) MW    (zero at night)
0 ≤ P_wind(t)   ≤ 8·wind_profile(t) MW     (zero at low/high wind)
0 ≤ P_ch(t)     ≤ 10 MW
0 ≤ P_dis(t)    ≤ 10 MW
0 ≤ P_grid(t)   ≤ 15 MW
```

---

## MATLAB Implementation Details

```matlab
% Objective function handle
cost_fn = @(x) C_diesel * sum(x(idx_diesel)) + ...
               C_solar  * sum(x(idx_solar))  + ...
               ...
               C_grid'  * x(idx_grid);

% Solver options
opts = optimoptions('fmincon', ...
    'Algorithm',           'interior-point', ...
    'MaxIterations',       2000, ...
    'OptimalityTolerance', 1e-7);

% Solve
[x_opt, fval, exitflag] = fmincon(cost_fn, x0, ...
    A_ineq, b_ineq, Aeq, beq, lb, ub, [], opts);
```

Key implementation choices:
- **No nonlinear constraint function** (`[]`) — all constraints are linear, so fmincon solves an LP-like problem internally.
- **Initial guess** `x0 = zeros(144,1)` — power balance is not satisfied at the start; fmincon handles this via its phase-1 feasibility correction.
- **Variable vector** has length 144 (6 variables × 24 hours), all continuous.

---

## Advantages

| Pro | Explanation |
|-----|-------------|
| Fast convergence | Typically < 1 second for this 144-variable problem |
| Flexible | Handles nonlinear objectives and constraints natively |
| No binary variables needed | Suitable when integer requirements are relaxed |
| Good accuracy | Interior-point is numerically robust |

## Disadvantages

| Con | Explanation |
|-----|-------------|
| Local optimum only | May not find global optimum for non-convex problems |
| No on/off logic | Cannot enforce diesel minimum stable generation via binary variables without manual approximation |
| No startup costs | Unit commitment costs not modelled |
| Simultaneous charge+discharge | Without binary variables, the solver may charge and discharge the battery at the same time (mathematically optimal but physically unrealistic) |

---

## When to Use NLP

- When the problem is **smooth and (nearly) convex**
- When **speed** is the priority and a local optimum is acceptable
- As a **relaxation** of a MILP to obtain lower bounds
- When binary decisions (on/off, charge/discharge) are not required

---

## References

- Nocedal, J., & Wright, S. J. (2006). *Numerical Optimization* (2nd ed.). Springer.
- MATLAB Documentation: [fmincon](https://www.mathworks.com/help/optim/ug/fmincon.html)
