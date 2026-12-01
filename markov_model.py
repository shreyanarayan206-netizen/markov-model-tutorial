"""Markov cohort model for cost-effectiveness analysis - educational example.
A 4-state time-homogeneous Markov model (Well -> Sick -> Sicker -> Dead)
comparing standard care with a new treatment. Implements half-cycle
correction and 3% discounting, computes QALYs, costs, and the ICER.

Structure follows standard health economics practice (see README references).
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def load_inputs():
    df = pd.read_csv(os.path.join(BASE, "data", "inputs.csv"), comment="#")
    vals = df.set_index("parameter")["value"]
    return pd.to_numeric(vals, errors="coerce").dropna()

def transition_matrix(p, strategy):
    """Build the annual transition probability matrix.
    States: 0=Well, 1=Sick, 2=Sicker, 3=Dead (absorbing).
    Each row must sum to 1; death is absorbing."""
    new = strategy == "new"
    p_ws = p["p_well_sick_new"] if new else p["p_well_sick_standard"]
    p_ss = p["p_sick_sicker_new"] if new else p["p_sick_sicker_standard"]
    m_w = p["background_mortality"]
    m_s = p["background_mortality"] + p["p_sick_death"]
    m_x = p["background_mortality"] + p["p_sicker_death"]
    T = np.array([
        [1 - p_ws - m_w, p_ws,          0.0, m_w],
        [0.0,            1 - p_ss - m_s, p_ss, m_s],
        [0.0,            0.0,           1 - m_x, m_x],
        [0.0,            0.0,           0.0, 1.0],
    ])
    assert np.allclose(T.sum(axis=1), 1.0), "Rows must sum to 1"
    return T

def state_values(p, strategy):
    new = strategy == "new"
    utils = np.array([p["utility_well"], p["utility_sick"], p["utility_sicker"], p["utility_dead"]])
    costs = np.array([
        p["cost_well_new"] if new else p["cost_well_standard"],
        p["cost_sick_new"] if new else p["cost_sick_standard"],
        p["cost_sicker"], p["cost_dead"],
    ])
    return utils, costs

def run_markov(p, strategy, half_cycle_correction=True):
    """Cohort trace with discounting. Returns discounted QALYs and costs per patient."""
    T = transition_matrix(p, strategy)
    utils, costs = state_values(p, strategy)
    n = int(p["n_cycles"])
    r = p["discount_rate"]

    state = np.array([1.0, 0.0, 0.0, 0.0])
    traces = [state.copy()]
    for _ in range(n):
        state = state @ T
        traces.append(state.copy())
    traces = np.array(traces)  # shape (n+1, 4)

    # Half-cycle correction: average occupancy at start and end of each cycle
    if half_cycle_correction:
        occ = (traces[:-1] + traces[1:]) / 2
    else:
        occ = traces[1:]

    disc = (1 + r) ** -np.arange(1, n + 1)
    qalys = float((occ[:, :3] @ utils[:3]) @ disc)
    costs_total = float((occ @ costs) @ disc)
    return qalys, costs_total, traces

def main():
    p = load_inputs()

    results = []
    traces_by = {}
    for strategy in ["standard", "new"]:
        q, c, traces = run_markov(p, strategy)
        results.append({"Strategy": strategy, "QALYs": round(q, 3),
                        "Cost (US$)": round(c, 0)})
        traces_by[strategy] = traces

    df = pd.DataFrame(results)
    q_std, c_std = df.loc[0, "QALYs"], df.loc[0, "Cost (US$)"]
    q_new, c_new = df.loc[1, "QALYs"], df.loc[1, "Cost (US$)"]
    icer = (c_new - c_std) / (q_new - q_std)
    df["ICER (US$/QALY)"] = ["", round(icer, 0)]
    print("=== Markov cohort model: standard care vs new treatment ===")
    print(df.to_string(index=False))
    wtp = p["wtp_threshold"]
    print(f"\nWTP threshold: US${wtp:,.0f}/QALY -> New treatment is "
          f"{'COST-EFFECTIVE' if icer < wtp else 'NOT cost-effective'}")

    df.to_csv(os.path.join(BASE, "results", "cea_results.csv"), index=False)

    # Cohort trace plot
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    labels = ["Well", "Sick", "Sicker", "Dead"]
    colors = ["#2a7f62", "#e0a458", "#c1554d", "#555555"]
    for ax, strategy in zip(axes, ["standard", "new"]):
        tr = traces_by[strategy]
        for j in range(4):
            ax.plot(tr[:, j], label=labels[j], color=colors[j])
        ax.set_title(f"Cohort trace: {strategy} care")
        ax.set_xlabel("Cycle (years)")
    axes[0].set_ylabel("Proportion of cohort")
    axes[0].legend()
    fig.tight_layout()
    fig.savefig(os.path.join(BASE, "figures", "cohort_trace.png"), dpi=150)
    print("Chart saved to figures/cohort_trace.png")

if __name__ == "__main__":
    main()
