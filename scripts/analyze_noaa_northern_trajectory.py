#!/usr/bin/env python3
"""Fixed descriptive NOAA onset trajectories; no legacy hypothesis refits.

Example:
  python scripts/analyze_noaa_northern_trajectory.py --source-zip SOURCE.zip \
    --result-zip ORIGINAL_RESULTS.zip --protocol-commit COMMIT

Outputs default to this repository's results directory. Dependencies are numpy,
pandas and h5py. The local source-audit h5py installation is an optional fallback.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import types
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STEM = "noaa_northern_trajectory_20261206"
SOURCE_SHA = "62f4d1f05590a8cd5ae7b1e3b6eafe61b6893ec84ccdd24ac0b66380fdf74713"
RESULT_SHA = "661aad2f3758be8375a43c01c5c13b7a9f065da5b93795dc05c3f01206d934bd"
PARSER_SHA = "dc318cee48efef8b70690428f5d9a6565ed5cf81faad547970fab11deaba2cf1"
PROTOCOL_SHA = "53c28793e45e28d91f907e75cfeb32fae0b98f200cb794798d50a86ab7d21dac"
REGIONS = ["all_north", "northamerica", "europe", "asia"]
NBOOT, SEED = 1000, 284606
EXPECTED_PATH_N = [9483, 9366, 9220, 9053, 8863, 8664]
META = ["chronology", "region", "country", "species", "lat", "lon", "clim_cell", "gpcc_i", "gpcc_j", "block5_cell"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def gzip_csv(df, path):
    df.to_csv(path, index=False, float_format="%.17g", compression={"method": "gzip", "mtime": 0})


def forbidden(*args, **kwargs):
    raise RuntimeError("Archived event selection and statistical fits are disabled")


def support(d):
    return {
        "events": int(d.event_id.nunique()), "chronologies": int(d.chronology.nunique()),
        "coordinate_pairs": int(d[["lat", "lon"]].drop_duplicates().shape[0]),
        "countries": int(d.country.nunique()), "climate_cells": int(d.clim_cell.nunique()),
        "blocks5": int(d.block5_cell.nunique()),
    }


def build_tables(meta, series, season, years):
    annual, eventlag = [], []
    for m in meta.to_dict("records"):
        if not 30 <= m["lat"] < 90:
            continue
        c = season[:, m["i"], m["j"]]
        g = series[m["chronology"]]
        valid = np.isfinite(c)
        if valid.sum() < 55 or np.nanstd(c) <= 0:
            continue
        threshold = float(np.nanquantile(c, .1))
        dry = valid & (c <= threshold)
        quiet = np.zeros(len(years), bool)
        for k in range(3, len(years)):
            quiet[k] = valid[k-3:k+1].all() and not dry[k-3:k+1].any() and np.isfinite(g[k])
        quiet_n = int(quiet.sum())
        Q = float(g[quiet].mean()) if quiet_n else np.nan
        common = {key: m[key] for key in ["chronology", "region", "country", "species", "lat", "lon", "clim_cell"]}
        common.update({"gpcc_i": int(m["i"]), "gpcc_j": int(m["j"]),
                       "block5_cell": f'{int(m["i"])//2}|{int(m["j"])//2}'})
        for k, year in enumerate(years):
            annual.append({**common, "year": int(year), "RWI": float(g[k]), "MJJA_mm": float(c[k]),
                           "climate_valid": bool(valid[k]), "RWI_valid": bool(np.isfinite(g[k])),
                           "drought": bool(dry[k]) if valid[k] else None, "quiet_year": bool(quiet[k]),
                           "quiet_n": quiet_n, "quiet_reference_Q": Q, "site_climate_eligible": True,
                           "drought_threshold_mm": threshold})
        for k in range(3, len(years)-2):
            if not (valid[k-3:k+1].all() and np.isfinite(g[k-3:k+1]).all() and dry[k] and not dry[k-1]):
                continue
            if quiet_n < 10:
                raise ValueError("Fixed quiet-reference gate fails for an entry chronology")
            B = float(g[k-3:k].mean())
            end = k
            while end+1 < len(years) and valid[end+1] and dry[end+1]:
                end += 1
            end_known = end+1 < len(years) and valid[end+1] and not dry[end+1]
            next_onset = None
            if end_known:
                for j in range(end+2, len(years)):
                    if not valid[j-1:j+1].all():
                        break
                    if dry[j] and not dry[j-1]:
                        next_onset = int(years[j])
                        break
            balanced = k+5 < len(years) and valid[k:k+6].all() and np.isfinite(g[k:k+6]).all()
            for lag in range(6):
                j = k + lag
                inside = j < len(years)
                path = inside and valid[k:j+1].all() and np.isfinite(g[k:j+1]).all()
                eventlag.append({**common, "event_id": f'{m["chronology"]}::{int(years[k])}',
                    "onset_year": int(years[k]), "year": int(years[k])+lag, "lag": lag,
                    "RWI": float(g[j]) if inside else np.nan, "base_B": B, "quiet_Q": Q, "quiet_n": quiet_n,
                    "continuous_path": bool(path), "balanced_lag5": bool(balanced),
                    "delta_B": float(g[j]-B) if path else np.nan,
                    "cumulative_B": float(np.sum(g[k:j+1]-B)) if path else np.nan,
                    "delta_Q": float(g[j]-Q) if path else np.nan,
                    "cumulative_Q": float(np.sum(g[k:j+1]-Q)) if path else np.nan,
                    "drought": bool(dry[j]) if inside and valid[j] else None,
                    "initial_drought_end_year": int(years[end]) if end_known else None,
                    "next_drought_onset_year": next_onset})
    return pd.DataFrame(annual), pd.DataFrame(eventlag)


def hierarchical_cells(d, delta, cumulative):
    # Each chronology contributes equally within a cell after averaging its events.
    ch = d.groupby(["clim_cell", "block5_cell", "chronology"], sort=True).agg(
        annual=(delta, "mean"), cumulative=(cumulative, "mean"), events=("event_id", "size")).reset_index()
    return ch.groupby(["clim_cell", "block5_cell"], sort=True).agg(
        annual=("annual", "mean"), cumulative=("cumulative", "mean"),
        chronologies=("chronology", "size"), events=("events", "sum")).reset_index()


def curves_with_bootstrap(eventlag):
    rng = np.random.default_rng(SEED)
    entry = eventlag[eventlag.lag.eq(0)]
    draws, bootstrap_metadata = {}, {}
    # Fixed block universes and shared draws move all lags and references together.
    for region in REGIONS:
        d = entry if region == "all_north" else entry[entry.region.eq(region)]
        blocks = sorted(d.block5_cell.unique())
        indexes = rng.integers(0, len(blocks), size=(NBOOT, len(blocks)))
        freq = np.zeros((NBOOT, len(blocks)), dtype=np.int64)
        for b in range(NBOOT):
            freq[b] = np.bincount(indexes[b], minlength=len(blocks))
        draws[region] = (blocks, freq)
        bootstrap_metadata[region] = {"blocks": len(blocks), "draw_counts_sha256": sha(freq.astype("<i8").tobytes())}
    curve_rows, cell_rows = [], []
    for variant, base, balanced in [
        ("main_pre3_available", "B", False),
        ("sensitivity_pre3_balanced_lag5", "B", True),
        ("sensitivity_quiet_available", "Q", False),
    ]:
        selected = eventlag[eventlag.continuous_path]
        if balanced:
            selected = selected[selected.balanced_lag5]
        for region in REGIONS:
            r = selected if region == "all_north" else selected[selected.region.eq(region)]
            blocks, freq = draws[region]
            for lag in range(6):
                d = r[r.lag.eq(lag)]
                cells = hierarchical_cells(d, f"delta_{base}", f"cumulative_{base}")
                cells.insert(0, "lag", lag)
                cells.insert(0, "region", region)
                cells.insert(0, "variant", variant)
                cell_rows.append(cells)
                stats = support(d)
                sums = cells.groupby("block5_cell").agg(annual=("annual", "sum"), cumulative=("cumulative", "sum"), n=("clim_cell", "size")).reindex(blocks, fill_value=0)
                denominator = freq @ sums.n.to_numpy(float)
                if not np.all(denominator > 0):
                    raise ValueError("A bootstrap replicate has no available cell")
                sampled = (freq @ sums[["annual", "cumulative"]].to_numpy(float)) / denominator[:, None]
                for j, measure in enumerate(["annual", "cumulative"]):
                    lo, hi = np.quantile(sampled[:, j], [.025, .975])
                    curve_rows.append({"variant": variant, "region": region, "lag": lag,
                        "measure": measure, "units": "RWI" if measure == "annual" else "RWI-years",
                        "role": "primary" if measure == "annual" else "supplementary",
                        "estimate": float(cells[measure].mean()), "lo": float(lo), "hi": float(hi),
                        "valid_draws": NBOOT, **stats})
    return pd.DataFrame(curve_rows), pd.concat(cell_rows, ignore_index=True), bootstrap_metadata


def validate(eventlag, curves, old_events):
    actual = eventlag[eventlag.continuous_path].groupby("lag").event_id.nunique().reindex(range(6)).tolist()
    if actual != EXPECTED_PATH_N:
        raise ValueError(f"Independent support audit differs: {actual}")
    keys = set(zip(eventlag.chronology, eventlag.onset_year))
    old_keys = set(zip(old_events.chronology, old_events.year))
    if not old_keys <= keys or len(old_keys) != 4489:
        raise ValueError("Archived primary events are not fully retained")
    available = eventlag[eventlag.continuous_path].sort_values(["event_id", "lag"])
    identity = {}
    for base in ["B", "Q"]:
        computed = available.groupby("event_id")[f"delta_{base}"].cumsum()
        identity[base] = float(np.max(np.abs(computed - available[f"cumulative_{base}"])))
    balanced_error = 0.
    for _, rows in curves[curves.variant.eq("sensitivity_pre3_balanced_lag5")].groupby("region"):
        a = rows[rows.measure.eq("annual")].sort_values("lag").estimate.to_numpy()
        c = rows[rows.measure.eq("cumulative")].sort_values("lag").estimate.to_numpy()
        balanced_error = max(balanced_error, float(np.max(np.abs(np.cumsum(a)-c))))
    if max(*identity.values(), balanced_error) > 1e-11:
        raise ValueError("Cumulative accounting identity failed")
    return {"continuous_paths_by_lag": actual, "archived_primary_keys_retained": len(old_keys),
            "event_cumulative_identity_max_error": identity, "balanced_mean_identity_max_error": balanced_error,
            "quiet_reference_min_years": int(eventlag.quiet_n.min()),
            "quiet_reference_entry_gate_failures": int((eventlag[eventlag.lag.eq(0)].quiet_n < 10).sum())}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-zip", type=Path, required=True)
    p.add_argument("--result-zip", type=Path, required=True)
    p.add_argument("--outdir", type=Path, default=ROOT / "results")
    p.add_argument("--protocol", type=Path, default=ROOT / "docs/NOAA_NORTHERN_TRAJECTORY_PROTOCOL_20261206.md")
    p.add_argument("--protocol-commit", default="f4a33e0d8f43e387aecda0ad72de070a71c7eff9")
    a = p.parse_args()
    protocol = a.protocol.read_bytes()
    if sha(protocol) != PROTOCOL_SHA:
        raise ValueError("Protocol does not match the frozen pre-outcome file")
    if sha(a.source_zip.read_bytes()) != SOURCE_SHA or sha(a.result_zip.read_bytes()) != RESULT_SHA:
        raise ValueError("Pinned source/result ZIP mismatch")
    with zipfile.ZipFile(a.result_zip) as z:
        if z.testzip() is not None:
            raise ValueError("Original result ZIP CRC mismatch")
        code = z.read("analyze_noaa_macro.py")
        old_events = pd.read_csv(io.BytesIO(z.read("north_MJJA_events.csv")))
    if sha(code) != PARSER_SHA:
        raise ValueError("Original parser hash mismatch")
    if importlib.util.find_spec("h5py") is None:
        fallback = ROOT / "build/noaa_onset_support/python_deps"
        if fallback.is_dir():
            sys.path.insert(0, str(fallback))
    a.outdir.mkdir(parents=True, exist_ok=True)
    target = lambda suffix: a.outdir / (STEM + suffix)
    lock = {"protocol_sha256": PROTOCOL_SHA, "protocol_commit": a.protocol_commit,
            "code_sha256": sha(Path(__file__).read_bytes()), "source_zip_sha256": SOURCE_SHA,
            "original_result_zip_sha256": RESULT_SHA, "original_parser_sha256": PARSER_SHA,
            "recorded_before_outcome_calculation_utc": datetime.now(timezone.utc).isoformat()}
    dump(target("_protocol_lock.json"), lock)
    module = types.ModuleType("archived_noaa_source_parser")
    exec(compile(code, "archived_analyze_noaa_macro.py", "exec"), module.__dict__)
    for name in ["events", "weighted_fit", "panel", "main"]:
        setattr(module, name, forbidden)
    with tempfile.TemporaryDirectory(prefix="noaa-trajectory-source-") as temp:
        meta, series, seasons, receipt, exclusions = module.load(a.source_zip, Path(temp))
    annual, eventlag = build_tables(meta, series, seasons["north_MJJA"], module.YEARS)
    if annual.chronology.nunique() != 1995 or eventlag.event_id.nunique() != 9483:
        raise ValueError("Fixed entry population changed")
    gzip_csv(annual, target("_annual.csv.gz"))
    gzip_csv(eventlag, target("_eventlag.csv.gz"))
    print("TABLES_WRITTEN", target("_annual.csv.gz"), target("_eventlag.csv.gz"), flush=True)
    source_receipt = {"protocol": lock, "source_urls_and_inner_files": receipt["sources"],
        "source_study": {"NOAA_study": 19886, "NOAA_study_url": "https://www.ncei.noaa.gov/access/paleo-search/study/19886", "paper_doi": "10.5194/cp-10-437-2014"},
        "original_archive_chronologies": len(meta), "parse_exclusions": len(exclusions),
        "source_zip_bytes": a.source_zip.stat().st_size, "result_zip_bytes": a.result_zip.stat().st_size}
    dump(target("_source_receipt.json"), source_receipt)
    curves, cells, boot_meta = curves_with_bootstrap(eventlag)
    verification = validate(eventlag, curves, old_events)
    curves.to_csv(target("_curves.csv"), index=False, float_format="%.17g")
    gzip_csv(cells, target("_percell.csv.gz"))
    summary = {"schema": "kanso.noaa_northern_trajectory.v1", "status": "completed_exploratory_descriptive_analysis",
        "protocol": lock, "source_receipt": target("_source_receipt.json").name,
        "entry_support": support(eventlag[eventlag.lag.eq(0)]),
        "balanced_lag5_support": support(eventlag[eventlag.lag.eq(5) & eventlag.continuous_path]),
        "annual_table_rows": len(annual), "eventlag_rows": len(eventlag),
        "entry_support_by_region": {region: support(eventlag[eventlag.lag.eq(0) & (True if region == "all_north" else eventlag.region.eq(region))]) for region in REGIONS},
        "estimands": {"primary": "annual RWI departure from immediately preceding 3-year mean",
                      "supplementary": "signed sum from onset through lag; lag5 contains six annual departures",
                      "weighting": "equal events within chronology, equal chronologies within climate cell, equal observed cells",
                      "sensitivities": ["same complete lag5 events at every lag", "quiet-year whole-period mean reference Q; same available paths"]},
        "bootstrap": {"draws": NBOOT, "seed": SEED, "method": "replacement resampling of fixed region-specific 5-degree GPCC-index blocks; shared counts for all lags and variants; lag-specific available-cell denominator", "interval": "pointwise percentile 2.5/97.5; conditional descriptive", "region_draws": boot_meta},
        "validation": verification, "curves": curves.to_dict("records"),
        "old_hypothesis_refits": 0, "regressions": 0, "section4_states": "implemented separately",
        "limitations": ["sampled northern network, not a forest-area mean", "standardized RWI and RWI-years, not percent growth, carbon or wood volume", "natural continuing and recurrent drought retained", "observational baseline-dependent trajectories, not causal effects", "pointwise intervals, not simultaneous bands or region-difference tests"]}
    dump(target(".json"), summary)
    paths = sorted(a.outdir.glob(STEM + "*"))
    manifest = {p.name: {"bytes": p.stat().st_size, "sha256": sha(p.read_bytes())} for p in paths if p.name != STEM+"_manifest.json"}
    dump(target("_manifest.json"), {"executed_code_sha256": lock["code_sha256"], "files": manifest})
    headline = curves[(curves.region.eq("all_north")) & (curves.lag.isin([0, 5]))]
    print(headline[["variant", "lag", "measure", "estimate", "lo", "hi", "events", "climate_cells"]].to_string(index=False), flush=True)
    print("VALIDATION", json.dumps(verification), flush=True)


if __name__ == "__main__":
    main()
