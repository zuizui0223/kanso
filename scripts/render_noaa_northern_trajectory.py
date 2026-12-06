#!/usr/bin/env python3
"""Render fixed descriptive northern-network results; never refit data."""
from pathlib import Path
import argparse
import hashlib
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root
    source = root / "results/noaa_northern_trajectory_20261206_curves.csv"
    data = pd.read_csv(source)
    keys = ["variant", "region", "lag", "measure"]
    assert not data.duplicated(keys).any()
    assert len(data) == 144
    assert (data.valid_draws == 1000).all()
    regions = [("northamerica", "North America"), ("europe", "Europe"), ("asia", "Asia")]
    variants = ["main_pre3_available", "sensitivity_pre3_balanced_lag5", "sensitivity_quiet_available"]
    colors = {variants[0]: "#176C83", variants[1]: "#424B53", variants[2]: "#A34F06"}
    styles = {variants[0]: "-", variants[1]: "--", variants[2]: ":"}
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 13,
        "axes.labelsize": 10.5, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#9BA5AA", "xtick.color": "#41494E", "ytick.color": "#41494E",
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.facecolor": "white",
    })
    fig, axs = plt.subplots(2, 3, figsize=(13, 8.0), sharex=True, sharey="row")
    fig.subplots_adjust(left=0.085, right=0.98, top=0.79, bottom=0.17, wspace=0.13, hspace=0.27)
    fig.text(0.085, 0.965, "Drought onset and growth across northern tree-ring networks", fontsize=20, fontweight="bold", color="#16323E", va="top")
    fig.text(0.085, 0.919, "38 countries  |  1,995 chronologies  |  455 sampled climate cells  |  onset years 1943–1998", fontsize=11, color="#4D5C64", va="top")
    handles = [
        Line2D([0], [0], color=colors[variants[0]], lw=2.3, marker="o", markersize=4, label="Prior 3-year baseline; available paths"),
        Line2D([0], [0], color=colors[variants[1]], lw=1.5, ls="--", label="Same baseline; complete 5-year paths"),
        Line2D([0], [0], color=colors[variants[2]], lw=2.0, ls=":", label="Climate-quiet reference years"),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.079, 0.88), ncol=3, frameon=False, fontsize=9.4, handlelength=2.7, columnspacing=1.8)
    for c, (region, title) in enumerate(regions):
        regiondata = data[data.region == region]
        initial = regiondata[(regiondata.variant == variants[0]) & (regiondata.lag == 0) & (regiondata.measure == "annual")].iloc[0]
        final = regiondata[(regiondata.variant == variants[0]) & (regiondata.lag == 5) & (regiondata.measure == "annual")].iloc[0]
        for r, measure in enumerate(["annual", "cumulative"]):
            ax = axs[r, c]
            ax.axhline(0, color="#707B83", lw=0.8, zorder=0)
            ax.grid(axis="y", color="#E9ECEE", lw=0.7, zorder=-1)
            for variant in variants:
                subset = regiondata[(regiondata.variant == variant) & (regiondata.measure == measure)].sort_values("lag")
                assert subset.lag.tolist() == list(range(6))
                if variant == variants[0]:
                    ax.fill_between(subset.lag, subset.lo, subset.hi, color=colors[variant], alpha=0.13, linewidth=0)
                ax.plot(subset.lag, subset.estimate, color=colors[variant], ls=styles[variant],
                        lw=2.3 if variant == variants[0] else 1.6,
                        marker="o" if variant == variants[0] else None, markersize=3.8,
                        zorder=3 if variant == variants[0] else 2)
            ax.text(0.0, 1.055, chr(ord("A")+r*3+c), transform=ax.transAxes, fontweight="bold", fontsize=12, color="#16323E")
            ax.set_xticks(range(6))
            ax.set_xlim(-0.15, 5.15)
            if r == 0:
                ax.set_title(title, pad=22, fontweight="bold")
                ax.text(0.5, 1.025, f"{int(initial.chronologies):,} chronologies · {int(initial.climate_cells):,} climate cells", transform=ax.transAxes, ha="center", va="bottom", fontsize=9, color="#5B6970")
                ax.set_ylim(-0.112, 0.042)
                ax.set_yticks([-0.10, -0.05, 0])
            else:
                ax.set_ylim(-0.39, 0.035)
                ax.set_yticks([-0.3, -0.2, -0.1, 0])
                ax.set_xlabel("Years from drought onset")
                ax.text(0.02, 0.06, f"Paths: {int(initial.events):,} at onset → {int(final.events):,} at year 5", transform=ax.transAxes, fontsize=9, color="#4D5C64")
        if c == 0:
            axs[0, c].set_ylabel("Annual departure (RWI)\nPrimary response")
            axs[1, c].set_ylabel("Cumulative departure (RWI-years)\nSupplementary response")
    fig.text(0.085, 0.099, "Means give equal weight to sampled climate cells, after averaging events within chronologies and chronologies within cells.", fontsize=9, color="#4D5C64")
    fig.text(0.085, 0.077, "Shading: pointwise 95% intervals from 1,000 spatial block resamples for the primary curve. Sensitivity lines show means only.", fontsize=9, color="#4D5C64")
    fig.text(0.085, 0.055, "Continuing and recurrent droughts remain in the trajectories. Year 5 cumulative values include six annual observations (years 0–5).", fontsize=9, color="#4D5C64")
    fig.text(0.085, 0.033, "Standardized radial-growth indices: neither percentage growth nor carbon loss. Regional contrasts are descriptive. NOAA / GPCC.", fontsize=9, color="#4D5C64")
    directory = root / "figures"
    directory.mkdir(exist_ok=True)
    outputs = []
    for ext in ["png", "pdf", "svg"]:
        p = directory / f"noaa_northern_trajectory_20261206.{ext}"
        fig.savefig(p, dpi=190 if ext == "png" else 300)
        outputs.append({"path": str(p.relative_to(root)), "bytes": p.stat().st_size, "sha256": sha(p)})
    plt.close(fig)
    displayed = data[data.region.isin([x[0] for x in regions])]
    assert len(displayed) == 108
    receipt = {"schema": "kanso.noaa_northern_trajectory.render.v1", "source": str(source.relative_to(root)),
               "source_sha256": sha(source), "script_sha256": sha(__file__), "displayed_estimate_rows": len(displayed),
               "new_fits": 0, "new_bootstraps": 0, "outputs": outputs}
    receiptfile = root / "results/noaa_northern_trajectory_20261206_render_receipt.json"
    receiptfile.write_text(json.dumps(receipt, indent=2)+"\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
