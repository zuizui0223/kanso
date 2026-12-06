#!/usr/bin/env python3
"""Fixed section 4: lag-5 index states and climate history of the onset cohort.

No fitted model, resampling, event-response selection, or recovery-time analysis.
Run from the repository root with numpy and pandas installed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

PROTOCOL_COMMIT = "f4a33e0d8f43e387aecda0ad72de070a71c7eff9"
PROTOCOL_SHA256 = "53c28793e45e28d91f907e75cfeb32fae0b98f200cb794798d50a86ab7d21dac"
PROTOCOL_BLOB_SHA = "d716eb6c51acc87594f48609bf8a13172f78b96a"
PERIOD = (1940, 2000)
HORIZON = 5
PANELS = ("all_north", "northamerica", "europe", "asia")
GROWTH_STATES = (
    "annual_negative__cumulative_negative",
    "annual_negative__cumulative_nonnegative",
    "annual_nonnegative__cumulative_negative",
    "annual_nonnegative__cumulative_nonnegative",
)
CLIMATE_STATES = (
    "initial_drought_ongoing",
    "ended_then_recurrence",
    "ended_without_recurrence",
    "climate_path_unknown",
)
META = ["event_id", "chronology", "region", "country", "species", "lat", "lon",
        "clim_cell", "gpcc_i", "gpcc_j", "block5_cell", "onset_year"]


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    return pd.read_csv(path, float_precision="round_trip")


def as_bool(series, name):
    if pd.api.types.is_bool_dtype(series.dtype):
        require(series.notna().all(), f"Missing boolean: {name}")
        return series.astype(bool)
    parsed = series.astype(str).str.lower().map({"true": True, "false": False,
                                               "1": True, "0": False})
    require(parsed.notna().all(), f"Invalid boolean: {name}")
    return parsed.astype(bool)


def support(d):
    return {
        "events": int(len(d)),
        "chronologies": int(d.chronology.nunique()),
        "climate_cells": int(d.clim_cell.nunique()),
        "spatial_blocks5": int(d.block5_cell.nunique()),
        "coordinate_pairs": int(len(d[["lat", "lon"]].drop_duplicates())),
        "countries": int(d.country.nunique()),
    }


def distribution(d, column, categories, cohort):
    """Retain zero contributions in each event -> chronology -> cell mean."""
    records = []
    for panel in PANELS:
        z = d if panel == "all_north" else d[d.region == panel]
        require(len(z) > 0, f"Empty panel {panel} in {cohort}")
        require(z[column].isin(categories).all(), f"Unknown state in {column}")
        onehot = pd.DataFrame({state: (z[column] == state).astype(float)
                               for state in categories}, index=z.index)
        onehot["chronology"] = z.chronology
        onehot["clim_cell"] = z.clim_cell
        chronology = onehot.groupby(["clim_cell", "chronology"], sort=True)[list(categories)].mean()
        cells = chronology.groupby(level="clim_cell")[list(categories)].mean()
        fractions = cells.mean(axis=0)
        require(np.isclose(fractions.sum(), 1., rtol=0, atol=1e-12),
                f"Weighted states do not partition {cohort}/{panel}")
        n = support(z)
        for state in categories:
            count = int((z[column] == state).sum())
            records.append({"panel": panel, "cohort": cohort, "state": state,
                            "raw_events": count, "raw_fraction": count / len(z),
                            "weighted_fraction": float(fractions[state]),
                            **{"denominator_" + key: value for key, value in n.items()}})
    return records


def climate_history(onset, years):
    """Annual-record tuples are (RWI valid, climate valid, drought, RWI)."""
    ended = False
    first_nondry_year = None
    first_recurrence_year = None
    unknown_reason = "none"
    first_unknown_year = None
    for year in range(onset, onset + HORIZON + 1):
        if not PERIOD[0] <= year <= PERIOD[1]:
            unknown_reason, first_unknown_year = "fixed_period_end", year
            break
        require(year in years, "Missing row in the fixed portable annual grid")
        _, climate_valid, drought, _ = years[year]
        if not climate_valid:
            unknown_reason, first_unknown_year = "internal_climate_missing", year
            break
        if year == onset:
            require(drought, "Entry year is not a drought")
        if not ended and not drought:
            ended, first_nondry_year = True, year
        elif ended and drought and first_recurrence_year is None:
            first_recurrence_year = year
    require(first_recurrence_year is None or first_recurrence_year >= onset + 2,
            "A distinct dry run cannot recur at onset lag 1")
    if unknown_reason != "none":
        state = "climate_path_unknown"
    elif not ended:
        state = "initial_drought_ongoing"
    elif first_recurrence_year is not None:
        state = "ended_then_recurrence"
    else:
        state = "ended_without_recurrence"
    return {
        "climate_state": state,
        "climate_path_complete": unknown_reason == "none",
        "climate_unknown_reason": unknown_reason,
        "first_unknown_climate_year": first_unknown_year,
        "first_nondry_year_by_lag5": first_nondry_year,
        "initial_drought_end_confirmed_by_lag5": first_nondry_year is not None,
        "initial_drought_end_year_by_lag5": None if first_nondry_year is None else first_nondry_year - 1,
        "first_recurrence_year_by_lag5": first_recurrence_year,
        "recurrence_observed_before_unknown": first_recurrence_year is not None and unknown_reason != "none",
    }


def observation_history(onset, years, last_rwi_year):
    """First failure partitions exclusions; additional flags may overlap."""
    flags = {"fixed_period_end": False, "RWI_record_end": False,
             "RWI_internal_missing": False, "internal_climate_missing": False}
    first_reason, first_year = "included", None
    for year in range(onset, onset + HORIZON + 1):
        reasons = []
        if not PERIOD[0] <= year <= PERIOD[1]:
            reasons.append("fixed_period_end")
        else:
            require(year in years, "Missing row in the fixed portable annual grid")
            rwi_valid, climate_valid, _, _ = years[year]
            if not rwi_valid:
                reasons.append("RWI_record_end" if year > last_rwi_year else "RWI_internal_missing")
            if not climate_valid:
                reasons.append("internal_climate_missing")
        for reason in reasons:
            flags[reason] = True
        if reasons and first_year is None:
            first_year, first_reason = year, "+".join(reasons)
    return {"growth_observation_status": first_reason,
            "first_observation_failure_year": first_year,
            **{"path_has_" + key: value for key, value in flags.items()}}


def self_checks():
    def path(pattern, start=1950):
        return {start + k: (True, x is not None, bool(x), 1.)
                for k, x in enumerate(pattern)}
    require(climate_history(1950, path([True] * 6))["climate_state"] == "initial_drought_ongoing",
            "Initial dry run check")
    require(climate_history(1950, path([True, True, False, False, False, False]))["climate_state"] == "ended_without_recurrence",
            "Initial run must not count as recurrence")
    require(climate_history(1950, path([True, False, True, False, False, False]))["first_recurrence_year_by_lag5"] == 1952,
            "Recurrence timing check")
    require(climate_history(1950, path([True, False, None, False, False, False]))["climate_unknown_reason"] == "internal_climate_missing",
            "Missing climate must not become no recurrence")
    require(climate_history(1998, path([True, False, False], 1998))["climate_unknown_reason"] == "fixed_period_end",
            "Fixed period-end check")
    # Unequal event and chronology counts: equal event weighting would give 4/5,
    # but the prescribed hierarchy gives ( (1 + 0)/2 + 1 )/2 = 3/4.
    toy = pd.DataFrame({"clim_cell": ["a", "a", "a", "a", "b"],
                        "chronology": ["a1", "a1", "a1", "a2", "b1"],
                        "state": [1., 1., 1., 0., 1.]})
    weighted = toy.groupby(["clim_cell", "chronology"]).state.mean().groupby(level=0).mean().mean()
    require(weighted == .75, "Unequal-cluster weighting check")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--self-check-only", action="store_true")
    args = parser.parse_args()
    self_checks()
    if args.self_check_only:
        print("Logical state, censoring and unequal-cluster checks passed.")
        return
    root = args.root.resolve()
    prefix = root / "results/noaa_northern_states_20261206"
    paths = {
        "protocol": root / "docs/NOAA_NORTHERN_TRAJECTORY_PROTOCOL_20261206.md",
        "eventlag": root / "results/noaa_northern_trajectory_20261206_eventlag.csv.gz",
        "annual": root / "results/noaa_northern_trajectory_20261206_annual.csv.gz",
        "availability_audit": root / "results/noaa_onset_support_20261206_events.csv.gz",
    }
    require(sha256(paths["protocol"]) == PROTOCOL_SHA256, "Frozen protocol SHA256 mismatch")
    inputs = {key: {"path": str(path.relative_to(root)), "sha256": sha256(path),
                    "bytes": path.stat().st_size} for key, path in paths.items()}
    events = read_csv(paths["eventlag"])
    annual = read_csv(paths["annual"])
    audit = read_csv(paths["availability_audit"])
    for column in ["continuous_path", "balanced_lag5"]:
        events[column] = as_bool(events[column], column)
    for column in ["RWI_valid", "climate_valid", "drought"]:
        annual[column] = as_bool(annual[column], column)
    require(not events.duplicated(["event_id", "lag"]).any(), "Duplicate event-lag")
    require(not annual.duplicated(["chronology", "year"]).any(), "Duplicate annual chronology-year")
    require(set(events.lag) == set(range(6)), "Unexpected lag domain")
    require(events.groupby("event_id").size().eq(6).all(), "Incomplete event-lag scaffold")
    require((events.year == events.onset_year + events.lag).all(), "Event calendar mismatch")
    require(np.array_equal(annual.RWI_valid.to_numpy(), np.isfinite(annual.RWI.to_numpy())),
            "RWI validity flag mismatch")
    require(np.array_equal(annual.climate_valid.to_numpy(), np.isfinite(annual.MJJA_mm.to_numpy())),
            "Climate validity flag mismatch")
    require(annual.groupby("chronology").year.apply(lambda x: set(x) == set(range(1940, 2001))).all(),
            "Portable annual table is not the complete fixed-year scaffold")
    expected_block = (events.gpcc_i.astype(int) // 2).astype(str) + "|" + (events.gpcc_j.astype(int) // 2).astype(str)
    require(events.block5_cell.eq(expected_block).all(), "Cell-block mapping differs from fixed protocol")
    require(events.groupby("clim_cell").block5_cell.nunique().eq(1).all(), "Cell spans spatial blocks")
    require(events.groupby("chronology").clim_cell.nunique().eq(1).all(), "Chronology changes climate cell")
    entry = events[events.lag == 0].copy().sort_values("event_id")
    lag5 = events[events.lag == 5].copy().sort_values("event_id")
    require(len(entry) == 9483 and entry.chronology.nunique() == 1995 and entry.clim_cell.nunique() == 455,
            "Frozen entry support changed")
    require(entry.continuous_path.all(), "Entry path is not observed")
    require(lag5.continuous_path.sum() == 8664, "Frozen lag-5 support changed")
    require(lag5.continuous_path.eq(lag5.balanced_lag5).all(), "Balanced cohort flag mismatch")
    require(set(entry.chronology) == set(annual.chronology), "Annual chronology support differs")
    for column in ["RWI_at_onset_available", "pre3_RWI_complete", "pre3_climate_complete",
                   "lag1_new_drought_started", "lag5_RWI_path_complete",
                   "lag5_climate_path_complete", "lag5_inside_fixed_period",
                   "lag5_initial_drought_ongoing", "lag5_new_drought_started"]:
        audit[column] = as_bool(audit[column], column)
    audit = audit[audit.RWI_at_onset_available & audit.pre3_RWI_complete & audit.pre3_climate_complete].copy()
    audit["event_id"] = audit.chronology + "::" + audit.onset_year.astype(int).astype(str)
    require(not audit.event_id.duplicated().any() and set(audit.event_id) == set(entry.event_id),
            "Entry keys disagree with independent availability audit")
    require(not audit.lag1_new_drought_started.any(), "Availability audit has a new dry run at lag 1")
    lookup, last_rwi = {}, {}
    for chronology, d in annual.groupby("chronology", sort=False):
        lookup[chronology] = {int(row.year): (bool(row.RWI_valid), bool(row.climate_valid),
                                            bool(row.drought), float(row.RWI))
                             for row in d[["year", "RWI_valid", "climate_valid", "drought", "RWI"]].itertuples(index=False)}
        last_rwi[chronology] = int(d.loc[d.RWI_valid, "year"].max())
    records = []
    lag5_lookup = lag5.set_index("event_id")
    for row in entry.itertuples(index=False):
        years = lookup[row.chronology]
        onset = int(row.onset_year)
        require(years[onset - 1][1] and not years[onset - 1][2], "Entry predecessor is not observed non-dry")
        require(all(years[y][0] and years[y][1] for y in range(onset - 3, onset + 1)), "Entry pre3/onset incomplete")
        record = {key: getattr(row, key) for key in META}
        record.update(climate_history(onset, years))
        record.update(observation_history(onset, years, last_rwi[row.chronology]))
        endpoint = lag5_lookup.loc[row.event_id]
        included = record["growth_observation_status"] == "included"
        require(included == bool(endpoint.continuous_path), "Annual reconstruction disagrees with lag-5 path flag")
        record["lag5_growth_path_complete"] = included
        record["lag5_year"] = onset + 5
        record["base_B"] = float(endpoint.base_B)
        record["delta_B_lag5"] = float(endpoint.delta_B) if included else None
        record["cumulative_B_lag5"] = float(endpoint.cumulative_B) if included else None
        if included:
            require(np.isfinite(endpoint.delta_B) and np.isfinite(endpoint.cumulative_B), "Missing complete-path outcome")
            annual_sign = "negative" if endpoint.delta_B < 0 else "nonnegative"
            cumulative_sign = "negative" if endpoint.cumulative_B < 0 else "nonnegative"
            record["growth_state"] = f"annual_{annual_sign}__cumulative_{cumulative_sign}"
        else:
            record["growth_state"] = "unobserved_lag5_path"
        records.append(record)
    states = pd.DataFrame(records).sort_values("event_id").reset_index(drop=True)
    audit = audit.set_index("event_id").loc[states.event_id]
    require(np.array_equal(states.climate_path_complete, audit.lag5_climate_path_complete), "Climate-path audit mismatch")
    require(np.array_equal(states.lag5_growth_path_complete,
                           audit.lag5_RWI_path_complete & audit.lag5_climate_path_complete), "Combined path audit mismatch")
    known = states.climate_path_complete.to_numpy()
    require(np.array_equal(states.loc[known, "climate_state"].eq("initial_drought_ongoing"),
                           audit.loc[known, "lag5_initial_drought_ongoing"]), "Initial-run audit mismatch")
    require(np.array_equal(states.loc[known, "climate_state"].eq("ended_then_recurrence"),
                           audit.loc[known, "lag5_new_drought_started"]), "Recurrence audit mismatch")
    require(np.array_equal(states.path_has_fixed_period_end, ~audit.lag5_inside_fixed_period), "Period-end audit mismatch")
    growth = states[states.lag5_growth_path_complete].copy()
    tables = {
        "growth_lag5": distribution(growth, "growth_state", GROWTH_STATES, "complete_lag5_8664"),
        "climate_lag5": distribution(states, "climate_state", CLIMATE_STATES, "entry_9483"),
        "climate_unknown_lag5": distribution(states, "climate_unknown_reason",
                                               ("none", "fixed_period_end", "internal_climate_missing"), "entry_9483"),
        "availability_lag5": distribution(states, "growth_observation_status",
                                            tuple(["included"] + sorted(set(states.growth_observation_status) - {"included"})), "entry_9483"),
    }
    outputs = {}
    for suffix, table in tables.items():
        path = Path(str(prefix) + "_" + suffix + ".csv")
        pd.DataFrame(table).to_csv(path, index=False)
        outputs[suffix] = {"path": str(path.relative_to(root)), "sha256": sha256(path)}
    event_path = Path(str(prefix) + "_events.csv.gz")
    states.to_csv(event_path, index=False, compression={"method": "gzip", "mtime": 0})
    outputs["events"] = {"path": str(event_path.relative_to(root)), "sha256": sha256(event_path)}
    summary = {
        "schema": "kanso.noaa_northern_states.v1",
        "status": "fixed_protocol_section4_descriptive_summary",
        "protocol": {"commit": PROTOCOL_COMMIT, "sha256": PROTOCOL_SHA256,
                     "git_blob_sha": PROTOCOL_BLOB_SHA, "section": 4},
        "script": {"path": "scripts/summarize_noaa_northern_states.py", "sha256": sha256(__file__)},
        "inputs": inputs, "outputs": outputs,
        "definitions": {
            "lag": 5, "cumulative_window": "onset through onset+5 inclusive (six annual values)",
            "growth_reference": "fixed mean of exact pre3 RWI, from the frozen main event-lag output",
            "sign": "negative iff value < 0; exact zero is nonnegative; no epsilon threshold",
            "weights": "equal events within chronology, equal chronologies within climate cell, equal observed cells within panel",
            "climate_recurrence": "a new dry run after at least one observed non-dry year; no pre3 eligibility gate on the new run",
            "climate_unknown": "any incomplete climate path is unknown even if recurrence was observed before that gap",
            "availability": "first chronological RWI/climate/period failure partitions exclusions; additional path flags can overlap",
            "interpretation": "fixed-time standardized-index states, not recovery success, physical carbon, or causal drought loss",
        },
        "entry_support": support(states), "complete_lag5_support": support(growth),
        "entry_support_by_source_region": {str(k): support(z) for k, z in states.groupby("region")},
        "complete_support_by_source_region": {str(k): support(z) for k, z in growth.groupby("region")},
        "overlapping_path_failure_counts": {key: int(states[key].sum()) for key in states if key.startswith("path_has_")},
        "checks": {"protocol_hash_verified": True, "independent_availability_keys_match": True,
                   "annual_reconstructed_paths_match_main": True, "climate_states_match_availability_audit": True,
                   "new_dry_run_at_lag1_events": 0, "one_block_per_climate_cell": True,
                   "weighted_categories_sum_to_one": True, "logical_self_checks": "passed"},
        "tables": tables,
        "new_models": 0, "new_bootstrap_runs": 0, "new_confirmatory_endpoints": 0,
    }
    Path(str(prefix) + ".json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    compact = {
        "entry": summary["entry_support"], "complete_lag5": summary["complete_lag5_support"],
        "all_north": {key: [{"state": row["state"], "n": row["raw_events"],
                              "weighted_fraction": row["weighted_fraction"]}
                             for row in value if row["panel"] == "all_north"]
                      for key, value in tables.items()},
    }
    print(json.dumps(compact, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
