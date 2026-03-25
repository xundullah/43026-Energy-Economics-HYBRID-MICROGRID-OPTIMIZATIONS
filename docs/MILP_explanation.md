# MILP Method — Mixed Integer Linear Programming Explanation

## Overview

The **MILP (Mixed Integer Linear Programming)** approach uses MATLAB's `intlinprog` solver to find the **globally optimal** hourly dispatch schedule for the hybrid microgrid. It extends the LP formulation with **binary (0/1) integer variables** to model discrete decisions such as diesel on/off status and battery charge/discharge mode exclusivity.

---

## Algorithm Theory

A MILP problem has the form:

```
min   f' · x
s.t.  A·x   ≤  b
      Aeq·x  =  beq
      lb  ≤  x  ≤  ub
      x_j ∈ {0, 1}  for j ∈ intcon    (binary integer variables)
```

The `intlinprog` solver uses **Branch-and-Bound (B&B)**:
1. Solve the LP **relaxation** (treat integer variables as continuous).
2. If the solution is not integer-feasible, **branch** by creating two sub-problems (one fixing a variable ≤ floor, another ≥ ceil).
3. **Bound** and prune sub-problems using LP lower bounds.
4. Repeat until the optimal integer solution is found.

Because the branching tree is exhaustively explored (with intelligent pruning), MILP **guarantees the global optimum**.

---

## Mathematical Formulation

### Decision Variables

| Variable | Type | Description |
|----------|------|-------------|
| `P_diesel(t)` | Continuous | Diesel output [MW] |
| `P_solar(t)` | Continuous | Solar output [MW] |
| `P_wind(t)` | Continuous | Wind output [MW] |
| `P_ch(t)` | Continuous | Battery charging power [MW] |
| `P_dis(t)` | Continuous | Battery discharging power [MW] |
| `P_grid(t)` | Continuous | Grid import [MW] |
| `u_diesel(t)` | **Binary** | Diesel ON (1) / OFF (0) |
| `u_start(t)` | **Binary** | Diesel starts at hour t |
| `u_stop(t)` | **Binary** | Diesel stops at hour t |
| `u_ch(t)` | **Binary** | Battery in charging mode (1) / discharging (0) |

Total: **144 continuous + 96 binary = 240 variables**

### Objective Function

```
min  Σ_{t=1}^{24} [ C_d · P_diesel(t)
                  + C_s · P_solar(t)
                  + C_w · P_wind(t)
                  + C_b · (P_ch(t) + P_dis(t))
                  + C_grid(t) · P_grid(t)
                  + C_start · u_start(t)
                  + C_stop  · u_stop(t) ]
```

### Constraints

**Power Balance:**
```
P_diesel(t) + P_solar(t) + P_wind(t) + P_dis(t) - P_ch(t) + P_grid(t) = Load(t)
```

**Battery SOC:**
```
SOC(t) = SOC_0 + Σ_{τ=1}^{t} [η_ch·P_ch(τ) - P_dis(τ)/η_dis] / E_max
SOC_min ≤ SOC(t) ≤ SOC_max
```

**Diesel Unit Commitment (Big-M constraints):**
```
P_diesel_min · u_diesel(t) ≤ P_diesel(t) ≤ P_diesel_max · u_diesel(t)
```

**Startup/Shutdown Logic:**
```
u_diesel(t) - u_diesel(t-1) = u_start(t) - u_stop(t)    ∀ t
```

**Battery Mutual Exclusivity (charge OR discharge, not both):**
```
P_ch(t)  ≤ P_batt_max · u_ch(t)
P_dis(t) ≤ P_batt_max · (1 - u_ch(t))
```

---

## MATLAB Implementation Details

```matlab
% Integer variable indices
intcon = [idx_u_diesel, idx_u_start, idx_u_stop, idx_u_ch];

% Solver options
opts = optimoptions('intlinprog', ...
    'Display',              'iter', ...
    'MaxTime',              300, ...
    'RelativeGapTolerance', 1e-4);

% Solve (purely linear objective: f'x)
[x_opt, fval, exitflag] = intlinprog(f, intcon, ...
    A_ineq, b_ineq, Aeq, beq, lb, ub, opts);
```

Key implementation choices:
- **Objective vector `f`** is dense with per-variable cost coefficients — enables direct matrix-vector product evaluation without anonymous functions.
- **Big-M constraints** link continuous power variables to binary status variables using the component capacity as the big-M value.
- **Startup/shutdown equality** is formulated as an additional block in `Aeq`/`beq` to keep the problem a true LP at each B&B node.

---

## Advantages

| Pro | Explanation |
|-----|-------------|
| **Global optimum guaranteed** | Branch-and-bound exhaustively searches the integer feasible set |
| **Binary decisions** | Diesel on/off, charge/discharge exclusivity modelled exactly |
| **Startup/shutdown costs** | Unit commitment costs explicitly included |
| **Physical realism** | Battery cannot simultaneously charge and discharge |
| **Minimum stable generation** | Diesel minimum load enforced when unit is ON |

## Disadvantages

| Con | Explanation |
|-----|-------------|
| Computationally heavier | B&B tree can grow exponentially in worst case |
| Linear only | Cannot model truly nonlinear costs (e.g., diesel heat rate curve) without piecewise linearisation |
| Requires Optimization Toolbox | `intlinprog` needs MATLAB's Optimization Toolbox |
| Problem size | Adding more binary variables (e.g., per-unit ramp-up rates) can slow convergence significantly |

---

## When to Use MILP

- When **on/off decisions** for generators or controllable loads are required
- When **startup/shutdown costs** must be included
- When **global optimality** is essential (e.g., regulatory reporting)
- For **unit commitment** problems (day-ahead scheduling)
- When the problem is **linear** (or can be linearised) — nonlinear effects require piecewise approximations

---

## References

- Conejo, A. J., Castillo, E., Minguez, R., & Garcia-Bertrand, R. (2006). *Decomposition Techniques in Mathematical Programming*. Springer.
- Morales, J. M. et al. (2014). *Integrating Renewables in Electricity Markets*. Springer.
- MATLAB Documentation: [intlinprog](https://www.mathworks.com/help/optim/ug/intlinprog.html)
