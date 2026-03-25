# Hybrid Microgrid Optimization: NLP vs MILP vs PSO

A comprehensive MATLAB repository comparing three optimization approaches for hybrid microgrid energy management systems. The goal is to **minimize the total electricity cost** for a small residential area (10 houses) over a 24-hour horizon with 1-hour resolution.

---

## Repository Structure

```
├── README.md                           # This file
├── LICENSE                             # MIT License
├── src/
│   ├── hybrid_microgrid_NLP.m         # Nonlinear Programming (fmincon)
│   ├── hybrid_microgrid_MILP.m        # Mixed Integer Linear Programming (intlinprog)
│   └── hybrid_microgrid_PSO.m         # Particle Swarm Optimization (particleswarm)
├── docs/
│   ├── NLP_explanation.md             # NLP method documentation
│   ├── MILP_explanation.md            # MILP method documentation
│   └── PSO_explanation.md             # PSO method documentation
└── examples/
    └── run_comparison.m               # Script to compare all three methods
```

---

## System Description

### Components

| # | Component | Capacity |
|---|-----------|----------|
| 1 | Diesel Generator | 20 MW |
| 2 | Solar PV Panels | 5 MW |
| 3 | Wind Turbines | 8 MW |
| 4 | Battery Energy Storage (BESS) | 10 MW power / 40 MWh energy |
| 5 | Grid Connection | 15 MW (buy/sell) |
| 6 | Load | 10 residential houses (~5 MW peak) |

### Constraints

1. **Battery SOC**: Must remain between 20% and 90%
2. **Solar**: Zero generation at night (hours 1–6 and 20–24)
3. **Wind**: Zero generation when wind speed < 3 m/s or > 25 m/s
4. **Peak hours**: Reduced grid usage during 7–9 am and 6–10 pm (higher tariff)
5. **Power balance**: Supply must equal demand at every hour

### Cost Parameters

| Source | Cost ($/MWh) |
|--------|-------------|
| Diesel | 80 |
| Solar O&M | 5 |
| Wind O&M | 10 |
| Battery wear | 15 |
| Grid (normal) | 60 |
| Grid (peak) | 150 |

---

## Problem Formulation

### Objective Function

Minimize total daily cost:

```
min  Σ_{t=1}^{24} [ C_d · P_diesel(t)
                   + C_s · P_solar(t)
                   + C_w · P_wind(t)
                   + C_b · (P_ch(t) + P_dis(t))
                   + C_grid(t) · P_grid(t)
                   + C_startup · u_start(t)   ]
```

### Power Balance Constraint

```
P_diesel(t) + P_solar(t) + P_wind(t) + P_dis(t) - P_ch(t) + P_grid(t) = Load(t)   ∀ t
```

### Battery State of Charge

```
SOC(t) = SOC(t-1) + [ η_ch · P_ch(t) - P_dis(t)/η_dis ] / E_max
0.20 ≤ SOC(t) ≤ 0.90
```

---

## Method Comparison

| Feature | NLP | MILP | PSO |
|---------|-----|------|-----|
| MATLAB Solver | `fmincon` | `intlinprog` | `particleswarm` |
| Optimality | Local optimum | **Global optimum** | Near-optimal |
| Variable Types | Continuous | Continuous + **Binary** | Continuous |
| Binary Variables | No | Yes (diesel on/off, charge/discharge) | No (penalty) |
| Startup Costs | No | **Yes** | Via penalty |
| Typical Speed | Fast | Medium | Slower |
| Constraint Handling | Direct | Direct | Penalty functions |
| Best For | Smooth, convex problems | Linear + integer problems | Non-convex, complex |

---

## Installation & Usage

### Requirements

- MATLAB R2019b or later
- **Optimization Toolbox** (for `fmincon`, `intlinprog`, `particleswarm`)

### Running Individual Methods

```matlab
% Run from MATLAB command window or IDE
cd src/

% Option 1: NLP (fmincon)
run hybrid_microgrid_NLP.m

% Option 2: MILP (intlinprog) - recommended for guaranteed optimum
run hybrid_microgrid_MILP.m

% Option 3: PSO (particleswarm)
run hybrid_microgrid_PSO.m
```

### Running the Full Comparison

```matlab
cd examples/
run run_comparison.m
```

---

## Results & Visualization

Each script produces **6 subplots**:

1. **Power Generation Mix** – stacked area chart of all sources vs. load
2. **Battery State of Charge** – SOC trajectory with min/max bounds
3. **Grid Usage vs. Price** – bar + line dual-axis chart
4. **Renewable Energy: Available vs. Used** – grouped bar chart
5. **Hourly Cost Breakdown** – stacked cost by source
6. **Load Profile** – with peak hours highlighted in red

Each script also prints:
- Total daily cost ($)
- Cost breakdown by source (%)
- Energy summary (MWh)
- Hourly schedule table

---

## References

1. Morales, J. M., Conejo, A. J., Madsen, H., Pinson, P., & Zugno, M. (2014). *Integrating Renewables in Electricity Markets*. Springer.
2. Lasseter, R. H. (2002). MicroGrids. *IEEE Power Engineering Society Winter Meeting*.
3. Eberhart, R., & Kennedy, J. (1995). A new optimizer using particle swarm theory. *MHS'95*.
4. MATLAB Documentation – [`intlinprog`](https://www.mathworks.com/help/optim/ug/intlinprog.html), [`fmincon`](https://www.mathworks.com/help/optim/ug/fmincon.html), [`particleswarm`](https://www.mathworks.com/help/gads/particleswarm.html)

---

## License

MIT License. See [LICENSE](LICENSE) for details.