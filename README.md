# Markov Cohort Model for Cost-Effectiveness Analysis

## Overview
This repository contains an original, educational **Markov cohort model**
built in Python to demonstrate the core methods of model-based
cost-effectiveness analysis (CEA) in health economics. It compares a
**new treatment** against **standard care** in a hypothetical cohort of
1,000 patients aged 55, over a 30-year horizon.

This is a self-contained learning project - the disease, treatment, and
all parameter values are illustrative, not from a specific trial.

## The Model

### Health states
A 4-state, time-homogeneous Markov model with annual cycles:

```
Well ──> Sick ──> Sicker ──> Dead (absorbing)
  └──────────────────┘^
       (direct mortality from any alive state)
```

- **Well**: has the condition but no progression
- **Sick**: progressed disease
- **Sicker**: advanced disease
- **Dead**: absorbing state

### Key methods implemented
- **Transition probability matrix**: each row sums to 1; death is absorbing
  (asserted in code)
- **Cohort trace**: state occupancy propagated cycle by cycle via
  `state x T`
- **Half-cycle correction**: within-cycle occupancy averaged between cycle
  start and end, per ISPOR-SMDM recommendations
- **Discounting**: 3% per year applied to both costs and QALYs (Indian
  reference case)
- **ICER**: incremental cost-effectiveness ratio of new treatment vs
  standard care, compared against a willingness-to-pay threshold of
  1x GDP per capita (US$2,182)

### Strategies
| | Standard care | New treatment |
|---|---|---|
| Disease incidence (Well->Sick) | 5%/yr | 4%/yr |
| Progression (Sick->Sicker) | 15%/yr | 10%/yr |
| Annual drug cost (Well state) | US$50 | US$300 |
| Annual management cost (Sick) | US$500 | US$400 |

## Results

| Strategy | QALYs | Cost (US$) | ICER (US$/QALY) |
|---|---|---|---|
| Standard care | 11.789 | 5,487 | - |
| New treatment | 12.598 | 6,946 | **1,803** |

At the WTP threshold of US$2,182/QALY, the new treatment is
**cost-effective**: it costs about US$1,803 per additional QALY gained.

![Cohort trace showing proportion of cohort in each health state over 30 cycles for standard care and new treatment](cohort_trace.png)(https://github.com/shreyanarayan206-netizen/markov-model-tutorial/blob/main/README.md)

The cohort traces show the new treatment shifting the cohort away from the
Sicker and Dead states over time.

## Repository Structure
```
markov-model-tutorial/
├── README.md
├── code/
│   └── markov_model.py     # Model with half-cycle correction + discounting
├── data/
│   └── inputs.csv          # All parameters (illustrative, with notes)
├── results/
│   └── cea_results.csv     # CEA output table
└── figures/
    └── cohort_trace.png    # Cohort trace plot
```

## How to Run
Requires Python 3.8+ with pandas, numpy, and matplotlib:
```
pip install pandas numpy matplotlib
python code/markov_model.py
```

## Key Assumptions
- Time-homogeneous transitions (probabilities constant over cycles); a
  time-dependent version would use age-specific mortality
- All parameters are illustrative and should be replaced with
  literature-sourced values for any real application
- No tunnel states, background morbidity, or treatment waning modelled

## Limitations
- Illustrative parameters only - not for policy use
- Deterministic base case; probabilistic sensitivity analysis (PSA) is a
  natural next extension
- No half-cycle correction alternatives (life-table, Simpson's rule) compared

## Extensions to Try
1. **PSA**: sample parameters from distributions and plot a cost-effectiveness
   acceptability curve
2. **Time-dependent transitions**: age-specific mortality from SRS life tables
3. **Tunnel states**: model first-year treatment effects separately
4. **Sensitivity analysis**: one-way tornado diagram on the ICER

## References
1. ISPOR-SMDM Modeling Task Force: best practices for cohort state-transition
   models (2012-2022)
2. Alarid-Escudero F, et al. An Introductory Tutorial on Cohort
   State-Transition Models in R Using a Cost-Effectiveness Analysis Example.
   Med Decis Making (DARTH-git Cohort-modeling-tutorial)
3. Prinja S, et al. Reference case for economic evaluations in India
4. HealthEconomics.wiki: Markov Model, half-cycle correction, discounting

## Contact
Shreya Narayan 
