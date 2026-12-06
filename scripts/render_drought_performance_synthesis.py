#!/usr/bin/env python3
"""Verify and render archived estimates; never fit a model or resample data.

Run from any directory with Python, numpy and matplotlib installed:
    python scripts/render_drought_performance_synthesis.py

The three archived result JSON files and the synthesis source manifest must
be present. Their Git blob IDs and every extracted estimate are checked before
writing a figure. Unit and sign changes are the only displayed transformations.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator


STEM = "drought_performance_synthesis_20261206"
MANIFEST = "results/drought_performance_synthesis_source_values_20261206.json"
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#228B77"
INK = "#253443"
GREY = "#6B7785"


def pointer(document, path):
    node = document
    for part in path.lstrip("/").split("/"):
        part = part.replace("~1", "/").replace("~0", "~")
        node = node[int(part)] if isinstance(node, list) else node[part]
    return node


def walk(node):
    if isinstance(node, dict):
        yield node
        for value in node.values():
            yield from walk(value)
    elif isinstance(node, list):
        for value in node:
            yield from walk(value)


def git_blob_sha(raw):
    return hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()


def verify_sources(root, manifest):
    swiss, sch = manifest["swiss"], manifest["schaerer"]
    specs = {
        name: (item["path"], item["git_blob_sha1"])
        for name, item in swiss["sources"].items()
    }
    specs["schaerer"] = (
        sch["provenance"]["source_result_file"],
        sch["provenance"]["source_blob_sha"],
    )
    originals, checks = {}, []
    for name, (path, expected_sha) in specs.items():
        raw = (root / path).read_bytes()
        actual_sha = git_blob_sha(raw)
        if actual_sha != expected_sha:
            raise ValueError(f"Archived source changed: {path}: {actual_sha}")
        originals[name] = json.loads(raw)
        checks.append({"path": path, "git_blob_sha1": actual_sha, "matched": True})

    endpoint_count = 0

    def same_stats(extracted, original):
        nonlocal endpoint_count
        for key in ("estimate", "lo", "hi", "valid_draws"):
            if extracted[key] != original[key]:
                raise ValueError(f"Extraction mismatch for {key}: {extracted}")
        if not extracted["lo"] <= extracted["estimate"] <= extracted["hi"]:
            raise ValueError("Invalid interval order")
        endpoint_count += 1

    for item in walk(swiss):
        if "estimate" in item and "json_pointer" in item:
            same_stats(item, pointer(originals[item["source"]], item["json_pointer"]))
    for item in walk(sch):
        if "estimate" in item and "json_pointer" in item:
            same_stats(item, pointer(originals["schaerer"], item["json_pointer"]))
    for name, path in sch["harvest_values"]["json_pointers"].items():
        source = pointer(originals["schaerer"], path)
        for item, original in zip(sch["harvest_values"][name], source, strict=True):
            same_stats(item, original)
    contrast = sch["N_yes_minus_no"]
    original = pointer(originals["schaerer"], contrast["json_pointer"])
    for name, item in contrast.items():
        if isinstance(item, dict):
            same_stats(item, original[name])
    acute = sch["acute_full16_support_sensitivity"]
    original = pointer(originals["schaerer"], acute["json_pointer"])
    for name in ("no", "yes"):
        same_stats(acute[name]["loss"], original[name]["loss"])

    net = sch["pooled"]["net"]
    residual = sch["pooled"]["remaining_positive_deficit"]
    for key, expected in (
        ("estimate", -net["estimate"]), ("lo", -net["hi"]), ("hi", -net["lo"])
    ):
        if residual[key] != expected:
            raise ValueError("Remaining deficit sign conversion changed")
    signs = sch["complete_block_signs"]
    rows = pointer(originals["schaerer"], signs["json_pointer"])
    if signs["rows"] != rows:
        raise ValueError("Complete block rows changed")
    if len(rows) != signs["n"] or sum(row["net"] < 0 for row in rows) != signs["negative_net_count"]:
        raise ValueError("Complete-block sign count changed")
    effects = swiss["panel_C"]["effects"]
    closure_error = abs(effects[0]["estimate"] - sum(x["estimate"] for x in effects[1:]))
    budget_error = abs(sch["pooled"]["loss_during"]["estimate"] - sch["pooled"]["excess_after"]["estimate"] - residual["estimate"])
    if max(closure_error, budget_error) > 1e-9:
        raise ValueError("Archived accounting identity no longer closes")
    return {
        "source_blobs": checks,
        "exact_endpoint_objects_checked": endpoint_count,
        "derived_deficit_sign_conversion_checked": True,
        "complete_block_rows_checked": len(rows),
        "component_closure_error_kg_per_ha": closure_error,
        "field_budget_closure_error_g_per_m2": budget_error,
    }


def transformed(item, factor=1):
    ends = [item["lo"] * factor, item["hi"] * factor]
    return item["estimate"] * factor, min(ends), max(ends)


def errors(items):
    values = np.array(items, dtype=float)
    return np.vstack((values[:, 0] - values[:, 1], values[:, 2] - values[:, 0]))


def style_axis(ax, axis="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines["left"].set_color("#BBC3CB")
    ax.spines["bottom"].set_color("#BBC3CB")
    ax.tick_params(colors=INK, length=3)
    ax.grid(axis=axis, color="#E3E7EB", linewidth=0.7)
    ax.set_axisbelow(True)


def figure_and_rows(manifest):
    swiss, sch = manifest["swiss"], manifest["schaerer"]
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11,
        "text.color": INK, "axes.labelcolor": INK,
        "axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 11,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": STEM, "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(15.2, 10.6), facecolor="white")
    fig.text(0.055, 0.969, "Forage yield and remaining drought losses", fontsize=22, weight="bold")
    fig.text(0.055, 0.939, "Archived estimates from two Swiss experimental contexts; outcomes and harvest windows differ among panels", fontsize=12, color=GREY)

    headings = [
        (0.055, 0.893, "A", "Seasonal whole-plot yield", "Mixture experiment, 2011–2013"),
        (0.555, 0.893, "B", "Relative seasonal loss", "Mixture minus monoculture reference"),
        (0.055, 0.462, "C", "Accounting for extra loss", "Four-species mixture; common species harvests"),
        (0.555, 0.462, "D", "Loss and subsequent compensation", "Separate ryegrass experiment, 2020; four harvests"),
    ]
    for x, y, letter, title, subtitle in headings:
        fig.text(x, y, letter, fontsize=17, weight="bold", color=INK)
        fig.text(x + 0.025, y, title, fontsize=15, weight="bold")
        fig.text(x + 0.025, y - 0.025, subtitle, fontsize=10.5, color=GREY)

    rows = []

    def record(panel, label, item, factor, unit, source):
        estimate, lo, hi = transformed(item, factor)
        rows.append({
            "panel": panel, "label": label, "units": unit,
            "estimate": estimate, "conditional_95_low": lo, "conditional_95_high": hi,
            "source_file": source, "json_pointer": item.get("json_pointer", item.get("source_json_pointer")),
            "display_multiplier": factor,
        })
        return estimate, lo, hi

    yield_source = swiss["sources"]["yield"]["path"]
    mass_source = swiss["sources"]["mass_at_risk"]["path"]
    field_source = sch["provenance"]["source_result_file"]

    ax = fig.add_axes([0.090, 0.600, 0.360, 0.240])
    style_axis(ax)
    x = np.arange(3)
    for arm, shift, color, label in (("control", -0.18, BLUE, "Control"), ("drought", 0.18, ORANGE, "Drought treatment")):
        values = [record("A", f"{g['category']}: {arm}", g[arm], 0.001, "t DM/ha", yield_source) for g in swiss["panel_A"]["groups"]]
        ax.bar(x + shift, [v[0] for v in values], width=0.33, color=color, alpha=0.88, label=label)
        ax.errorbar(x + shift, [v[0] for v in values], yerr=errors(values), fmt="none", ecolor=INK, elinewidth=1, capsize=3)
        for xpos, (point, low, high) in zip(x + shift, values):
            ax.text(xpos, high + 0.34, f"{point:.2f}", ha="center", fontsize=9, color=INK)
    ax.set_xticks(x, ["Monocultures\n(4 averaged)", "Two species\n(6 mixtures averaged)", "Four species\n(equal mixture)"])
    ax.set_ylabel(r"Seasonal harvest (t DM ha$^{-1}$)")
    ax.set_ylim(0, 18.2)
    ax.yaxis.set_major_locator(MultipleLocator(4))
    ax.legend(loc="upper left", frameon=False, ncols=2, fontsize=9, bbox_to_anchor=(-0.01, 1.01))
    fig.text(0.090, 0.516, "A/B: 174 plot-years, 120 physical plots; two sites.\nDrought bars include all seasonal harvests, including recovery.", fontsize=10, color=GREY, linespacing=1.4)

    ax = fig.add_axes([0.665, 0.605, 0.290, 0.230])
    style_axis(ax, axis="x")
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=GREY, linewidth=1.1, linestyle=(0, (3, 3)))
    for y, group in zip([1, 0], swiss["panel_B"]["groups"]):
        point, low, high = record("B", group["category"], group["fractional_loss_difference"], 100, "percentage points", yield_source)
        ax.errorbar(point, y, xerr=[[point - low], [high - point]], fmt="o", color=ORANGE, ecolor=ORANGE, markersize=7, capsize=4, elinewidth=1.8)
        ax.text(-4.05, y + 0.29, f"{point:+.2f}  [{low:+.2f}, {high:+.2f}]", fontsize=10.5)
    ax.set_yticks([1, 0], ["Two species", "Four species"])
    ax.tick_params(axis="y", length=0, pad=8)
    ax.set_xlim(-4.3, 7.4)
    ax.set_ylim(-0.6, 1.65)
    ax.set_xlabel("Difference in loss (percentage points)", labelpad=8)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    fig.text(0.665, 0.516, "Positive = larger proportional loss in mixtures.\nBoth conditional ranges include zero.", fontsize=10, color=GREY, linespacing=1.4)

    ax = fig.add_axes([0.177, 0.166, 0.273, 0.249])
    style_axis(ax, axis="x")
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=GREY, linewidth=1.1, linestyle=(0, (3, 3)))
    labels = ["Total difference", "Control-yield scale", "Species allocation", "Other response\ndifference"]
    for y, item, label in zip([3, 2, 1, 0], swiss["panel_C"]["effects"], labels):
        point, low, high = record("C", item["key"], item, -1, "kg DM/ha", mass_source)
        color = INK if y == 3 else GREEN
        ax.errorbar(point, y, xerr=[[point - low], [high - point]], fmt="D" if y == 3 else "o", color=color, ecolor=color, markersize=7, capsize=4, elinewidth=1.6)
        ax.text(-480, y + 0.28, f"{point:.0f}  [{low:.0f}, {high:.0f}]", fontsize=10)
    ax.axhline(2.55, color="#DAE0E5", linewidth=0.8)
    ax.set_yticks([3, 2, 1, 0], labels)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.set_xlim(-550, 1500)
    ax.set_ylim(-0.6, 3.65)
    ax.set_xlabel(r"Extra harvested loss (kg DM ha$^{-1}$)", labelpad=8)
    ax.xaxis.set_major_locator(MultipleLocator(500))
    fig.text(0.055, 0.088, "C: 90 plot-years, 60 physical plots; 5/5/4 common cuts.\nAlgebraic accounting; a different yield measure and window from A/B.", fontsize=10, color=GREY, linespacing=1.4)

    ax = fig.add_axes([0.610, 0.166, 0.345, 0.249])
    style_axis(ax)
    fields = [("loss_during", "Drought-period\nloss", ORANGE), ("excess_after", "Recovery\nsurplus", GREEN), ("net", "Remaining\nloss", INK)]
    values = [record("D", name, sch["pooled"][name], -1 if name == "net" else 1, "g DM/m2", field_source) for name, _, _ in fields]
    ax.bar(np.arange(3), [v[0] for v in values], width=0.57, color=[f[2] for f in fields], alpha=0.88)
    ax.errorbar(np.arange(3), [v[0] for v in values], yerr=errors(values), fmt="none", ecolor=INK, elinewidth=1.1, capsize=4)
    for xpos, (point, low, high) in enumerate(values):
        ax.text(xpos, high + 3.8, f"{point:.1f}", ha="center", fontsize=11)
    offset = record("D annotation", "offset_ratio", sch["pooled"]["offset_ratio"], 100, "% of earlier loss", field_source)
    ax.text(0.97, 0.94, f"{offset[0]:.1f}% offset\n[{offset[1]:.1f}, {offset[2]:.1f}]", transform=ax.transAxes, ha="right", va="top", fontsize=11, color=GREEN, weight="bold")
    ax.set_xticks(np.arange(3), [f[1] for f in fields])
    ax.set_ylabel(r"Harvested dry matter (g m$^{-2}$)")
    ax.set_ylim(0, 161)
    ax.yaxis.set_major_locator(MultipleLocator(40))
    fig.text(0.575, 0.088, "D: 8 complete control/drought pairs; four per N stratum.\nAll eight pairs retained a deficit at the end of the observed window.", fontsize=10, color=GREY, linespacing=1.4)

    fig.text(0.055, 0.028, "Bars and whiskers show existing point estimates and conditional 95% bootstrap ranges. No new fitting or resampling. See caption for design limits.", fontsize=9.5, color=GREY)
    return fig, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root.resolve()
    manifest = json.loads((root / MANIFEST).read_text())
    verification = verify_sources(root, manifest)
    figure, rows = figure_and_rows(manifest)
    output = root / "figures"
    output.mkdir(parents=True, exist_ok=True)
    produced = []
    for extension in ("png", "svg", "pdf"):
        path = output / f"{STEM}.{extension}"
        metadata = {"Creator": "kanso archived-result synthesis"}
        if extension == "pdf":
            metadata.update({"CreationDate": None, "ModDate": None})
        elif extension == "svg":
            metadata["Date"] = "2026-12-06"
        figure.savefig(path, dpi=300, metadata=metadata)
        produced.append(path)
    plt.close(figure)
    table = root / "results" / f"{STEM}_figure_values.csv"
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    produced.append(table)
    receipt = {
        "schema": "kanso.synthesis_render_receipt.v1",
        "date": "2026-12-06", "source_read_commit": manifest["source_read_commit"],
        "source_manifest": MANIFEST,
        "source_manifest_sha256": hashlib.sha256((root / MANIFEST).read_bytes()).hexdigest(),
        "verification": verification, "displayed_estimates": len(rows),
        "new_empirical_fits": 0, "new_statistical_tests": 0, "new_bootstrap_runs": 0,
        "software": {"matplotlib": matplotlib.__version__, "numpy": np.__version__},
        "outputs": [
            {"path": str(path.relative_to(root)), "bytes": path.stat().st_size,
             "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
            for path in produced
        ],
    }
    receipt_path = root / "results/drought_performance_synthesis_render_receipt_20261206.json"
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"verification": verification, "outputs": receipt["outputs"], "displayed_estimates": len(rows)}, indent=2))


if __name__ == "__main__":
    main()
