# PSO Method — Particle Swarm Optimization Explanation

## Overview

**PSO (Particle Swarm Optimization)** is a population-based metaheuristic inspired by the social behaviour of bird flocking and fish schooling. MATLAB's `particleswarm` solver (Global Optimization Toolbox) is used to find a **near-optimal** dispatch schedule for the hybrid microgrid. Hard constraints are handled via **penalty functions** embedded in the objective.

---

## Algorithm Theory

PSO maintains a **swarm** of `N` candidate solutions ("particles"). Each particle has:

- A **position** `x_i` — the current candidate solution
- A **velocity** `v_i` — the direction and magnitude of update
- A **personal best** `p_i` — the best position this particle has ever visited
- The **global best** `g` — the best position found by any particle in the swarm

At each iteration, each particle updates its velocity and position:

```
v_i(k+1) = w · v_i(k)
           + c1 · r1 · (p_i - x_i(k))     % cognitive (personal best)
           + c2 · r2 · (g  - x_i(k))      % social    (global best)

x_i(k+1) = x_i(k) + v_i(k+1)
```

| Parameter | Typical Value | Description |
|-----------|---------------|-------------|
| `w` | 0.729 | Inertia weight (controls exploration vs exploitation) |
| `c1` | 1.49445 | Cognitive coefficient |
| `c2` | 1.49445 | Social coefficient |
| `r1, r2` | Uniform [0,1] | Random perturbations |

The algorithm terminates when the maximum number of iterations is reached or when stagnation is detected.

---

## Constraint Handling via Penalty Functions

Unlike NLP/MILP, PSO operates on an **unconstrained** search space. Physical constraints are embedded as penalty terms added to the economic cost:

### Objective with Penalties

```
J(x) = economic_cost(x)
     + λ_bal · Σ_t (balance_error(t))²
     + λ_SOC · Σ_t max(0, SOC(t) - SOC_max)²
     + λ_SOC · Σ_t max(0, SOC_min - SOC(t))²
```

| Symbol | Value | Description |
|--------|-------|-------------|
| `λ_bal` | 10⁵ $/MW | Power balance violation penalty weight |
| `λ_SOC` | 10⁵ $/p.u. | SOC violation penalty weight |

Choosing large penalty weights encourages the swarm to avoid infeasible regions, but values too large can cause numerical issues or slow convergence.

---

## Mathematical Formulation

The economic cost is identical to the NLP formulation:

```
economic_cost(x) = Σ_{t=1}^{24} [ C_d · P_diesel(t)
                                 + C_s · P_solar(t)
                                 + C_w · P_wind(t)
                                 + C_b · (P_ch(t) + P_dis(t))
                                 + C_grid(t) · P_grid(t) ]
```

Box constraints (variable bounds) are enforced directly by `particleswarm`:

```
0 ≤ P_diesel(t) ≤ 20 MW
0 ≤ P_solar(t)  ≤ 5·solar_profile(t) MW
0 ≤ P_wind(t)   ≤ 8·wind_profile(t) MW
0 ≤ P_ch(t)     ≤ 10 MW
0 ≤ P_dis(t)    ≤ 10 MW
0 ≤ P_grid(t)   ≤ 15 MW
```

---

## MATLAB Implementation Details

```matlab
% Penalised objective function
obj_fn = @(x) pso_objective(x, hours, ..., penalty_balance, penalty_SOC);

% PSO options
pso_opts = optimoptions('particleswarm', ...
    'SwarmSize',           200, ...
    'MaxIterations',       500, ...
    'FunctionTolerance',   1e-6, ...
    'MaxStallIterations',  50);

% Solve (bounds only, no explicit linear constraints)
[x_opt, fval, exitflag] = particleswarm(obj_fn, n_vars, lb, ub, pso_opts);
```

Key implementation choices:
- **SwarmSize = 200** — larger swarm improves exploration of the 144-dimensional search space.
- **MaxIterations = 500** — provides sufficient convergence budget.
- **MaxStallIterations = 50** — terminates early if no improvement is found.
- **`rng(42)`** — fixed random seed ensures reproducible results.
- The **local function** `pso_objective` is defined at the bottom of the script to avoid anonymous-function closure overhead.

---

## Advantages

| Pro | Explanation |
|-----|-------------|
| **No gradient needed** | Works on non-smooth, discontinuous, or black-box objectives |
| **Good global search** | Population diversity helps escape local minima |
| **Simple to implement** | No constraint Jacobians or Hessians required |
| **Flexible** | Easily handles nonlinear, non-convex problems |
| **Binary decisions** (approximate) | Can model on/off logic via penalty without adding integer variables |

## Disadvantages

| Con | Explanation |
|-----|-------------|
| **Near-optimal only** | No guarantee of finding the global optimum |
| **Slower** | 200 particles × 500 iterations = 100,000 function evaluations |
| **Penalty tuning** | Penalty weights must be carefully chosen; too small → infeasible, too large → poor convergence |
| **Stochastic** | Results vary between runs unless a fixed random seed is used |
| **Constraint satisfaction** | Power balance error may not be exactly zero |

---

## When to Use PSO

- When the problem is **non-convex** or **non-smooth** (e.g., nonlinear battery ageing models)
- When **gradient information is unavailable** (simulation-based objectives)
- When **integer variables** are to be avoided but discrete behaviour is needed (via penalty)
- As a **baseline comparison** to validate MILP/NLP solutions
- For **preliminary exploration** of a new problem before formulating a rigorous MILP

---

## References

- Kennedy, J., & Eberhart, R. (1995). Particle swarm optimization. *Proceedings of ICNN'95*.
- Shi, Y., & Eberhart, R. (1998). A modified particle swarm optimizer. *IEEE ICEC 1998*.
- MATLAB Documentation: [particleswarm](https://www.mathworks.com/help/gads/particleswarm.html)
