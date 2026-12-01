"""Plot model geometry dependency, elevation convergence, and the board budget."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compare_phase3 import finish
from convergence_runs import ROOT
from reduce_crossings import table


def main():
    db=table(ROOT/"crossing_database.csv")
    cases=table(ROOT/"07_s_bend_final"/"all_cases.csv")
    previous=table(ROOT/"00_baseline_audit"/"phase2_sbend_cases.csv")
    budget=table(ROOT/"08_board_prediction"/"board_engineering_budget.csv")
    fig, axs=plt.subplots(1,2,figsize=(10.8,4.25),layout="constrained")
    for kind,label,style in (("BeamPROP legacy geometry","Legacy transverse width","x"),
                             ("BeamPROP normal core","7 µm normal width", "o"),
                             ("FullWAVE","FullWAVE full domain","s"),
                             ("FullWAVE symmetry trial","FullWAVE half domain","^")):
        for ax,key in zip(axs,("excess_il_db","forward_xt_db")):
            selected=[r for r in db if r["solver"]==kind and r["scope"]=="fund" and
                      r["structure"]=="line_line" and r.get(key)]
            if selected:
                ax.scatter([float(r["angle_deg"]) for r in selected],[float(r[key]) for r in selected],
                           marker=style,s=25,label=label)
    for ax, label in zip(axs,("Fundamental excess IL (dB)","Forward XT candidate (dB)")):
        ax.set(xlabel="Crossing angle (deg)",ylabel=label)
        ax.grid(alpha=.2)
        ax.legend(fontsize=7)
    finish(fig,"angular_crossing_evidence")

    fig,axs=plt.subplots(1,2,figsize=(10.6,4.25),layout="constrained")
    for ax,kind,caption in zip(axs,("fund","guided"),("Fundamental","Guided-mode sum")):
        for h in (150,350,450,700):
            keyed={}
            for r in previous+cases:
                if int(r["height_um"])==h and (float(r["dz_um"]),float(r["pad_um"]),
                    float(r["grid_offset"]),r["boundary"]) == (1.,24.,0.,"BC_STBC"):
                    keyed[float(r["dx_um"])]=float(r[f"l{kind}_db"])
            ax.plot(sorted(keyed),[keyed[g] for g in sorted(keyed)],".-",label=f"{h} µm")
        ax.invert_xaxis()
        ax.set(xlabel="Transverse spacing (µm)",ylabel="S-bend excess IL (dB)",title=caption)
        ax.legend()
        ax.grid(alpha=.2)
    finish(fig,"sbend_mesh_sequence")

    fig,ax=plt.subplots(figsize=(7.6,4.25),layout="constrained")
    for k,label in (("nominal_prop_db","Nominal propagation"),
                    ("prop_plus_fund_budget_db","Propagation + fundamental S-bend"),
                    ("prop_plus_guided_budget_db","Propagation + guided S-bend")):
        values=sorted(float(r[k]) for r in budget if r[k])
        ax.plot(values, np.arange(1,len(values)+1)/len(values),label=label)
    ax.set(xlabel="Available loss budget (dB)",ylabel="Empirical cumulative fraction")
    ax.legend(fontsize=8)
    ax.grid(alpha=.2)
    finish(fig,"board_engineering_budget")

    scenario = ROOT/"08_board_prediction"/"board_crossing_engineering_budget.csv"
    if scenario.is_file():
        rows = table(scenario)
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        for scope, label in (("fund", "Fundamental"), ("guided", "Guided modes")):
            for axis, key in zip(axes, ("engineering_il_complete_for_crossings_db",
                                        "direct_xt_covered_incoherent_db")):
                values = sorted(float(row[f"{scope}_{key}"]) for row in rows if row.get(f"{scope}_{key}"))
                if values:
                    axis.plot(values, np.arange(1, len(values)+1)/len(values), label=f"{label} (N={len(values)})")
        provisional = sorted(float(row["guided_relative_scenario_board_il_db"])
                             for row in rows if row.get("guided_relative_scenario_board_il_db"))
        if provisional:
            axes[0].step(provisional, np.arange(1, len(provisional)+1)/len(provisional), where="post",
                         linestyle="--", label=f"Guided matched-ratio scenario (N={len(provisional)})")
        axes[0].set(xlabel="Route engineering loss (dB)", title="Routes with crossing-loss inputs")
        axes[1].set(xlabel="Direct crosstalk subtotal (dB)", title="Routes with resolved contributions")
        for axis in axes:
            axis.set(ylabel="Empirical cumulative fraction")
            axis.grid(alpha=.2)
            axis.legend(fontsize=8)
        finish(fig, "board_crossing_engineering")


if __name__=="__main__":
    main()

