#!/usr/bin/env python3
"""Frozen, publication-informed Künzi observed-harvest balance.

Only the four exact source files specified in the 2026-12-06 protocol are
accepted. Missing or changed inputs stop before CSV parsing or estimation.
The output describes retained-cohort harvested biomass, not ecosystem NPP.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


EXPECTED_INPUTS = {
    "Abundance_data.csv": (96732, "77d07969f48651768326b5f16ec0c2232974b7b5cc192dfd09b0859af4c363f5"),
    "Biomass_data.csv": (58661, "cc2efe49133e2fcf343238943eef4a38edaa126cac96f497eb0d22c0be8bba9c"),
    "Species_traits_data.csv": (2900, "7c207b729f2476694a3f961bbf56cd151ed42df6af9e6928d3c53d196eccaf39"),
    "README.md": (8813, "ab1db5004f1f110323f63999a7e379424ccce3723a56feb45e2fc3079218ee7b"),
}
TREATMENTS = ("t0", "t2", "t3", "t4")
DURATIONS = {"t0": 0, "t2": 134, "t3": 177, "t4": 220}
HABITATS = ("FES", "BRO", "ARR", "CYN")
SCOPES = ("overall_equal_habitat",) + HABITATS
HARVESTS = ("h1", "h2", "h3", "h4")
BIOMASS = tuple(f"biomass.{h}" for h in HARVESTS)
DATES = tuple(f"date.{h}" for h in HARVESTS)
AREA_M2 = 0.54
N_BOOT = 5000
SEED = 202612064
MISSING = {"", "NA", "N/A", "n/a", "NaN", "nan"}
PROTOCOL = "docs/KUNZI_HARVEST_BALANCE_PROTOCOL_20261206.md"


class AnalysisGateError(ValueError):
    """An unresolved input/design problem, never a reason to alter the cohort."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AnalysisGateError(message)


def sha256(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2,
                               allow_nan=False) + "\n", encoding="utf-8")


def verify_sources(source_dir: Path) -> tuple[dict, dict[str, bytes]]:
    """Hash all files before any parser is allowed to run."""
    audit, payloads = {}, {}
    for name, (size, digest) in EXPECTED_INPUTS.items():
        entry = {"expected_bytes": size, "expected_sha256": digest}
        try:
            content = (source_dir / name).read_bytes()
        except OSError as exc:
            entry.update(status="unavailable", error=str(exc))
        else:
            actual_digest = sha256(content)
            entry.update(actual_bytes=len(content), actual_sha256=actual_digest)
            entry["status"] = ("verified" if len(content) == size
                               and actual_digest == digest else "mismatch")
            if entry["status"] == "verified":
                payloads[name] = content
        audit[name] = entry
    return audit, payloads


def parse_csv(content: bytes, required: set[str], name: str) -> tuple[pd.DataFrame, dict]:
    """Recognize an unambiguous delimiter by named fields; do not guess values."""
    text = content.decode("utf-8-sig")
    candidates = []
    for delimiter in (",", ";", "\t"):
        header = next(csv.reader(io.StringIO(text), delimiter=delimiter), [])
        if required.issubset(set(header)) and len(header) == len(set(header)):
            candidates.append(delimiter)
    require(len(candidates) == 1,
            f"{name}: missing/duplicate named columns or ambiguous CSV delimiter")
    frame = pd.read_csv(io.StringIO(text), sep=candidates[0], dtype=str,
                        keep_default_na=False)
    return frame, {"delimiter": candidates[0], "encoding": "utf-8-sig",
                   "columns": list(frame.columns), "rows": len(frame),
                   "numeric_format": "decimal point; no locale conversion"}


def numeric_column(frame: pd.DataFrame, column: str, *, missing_ok=False) -> pd.Series:
    raw = frame[column].astype(str).str.strip()
    missing = raw.isin(MISSING)
    values = pd.to_numeric(raw.mask(missing), errors="coerce")
    require(not bool((~missing & ~np.isfinite(values)).any()),
            f"{column}: nonnumeric or infinite source values; parsing amendment required")
    require(missing_ok or not bool(missing.any()), f"{column}: missing values")
    return values.astype(float)


def validate_cohort(payloads: dict[str, bytes]) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    traits, trait_schema = parse_csv(payloads["Species_traits_data.csv"],
                                    {"species", "species.abbr", "SLA", "MRD"},
                                    "Species_traits_data.csv")
    required = {"plot", "treatment", "drought.length", "subplot.type", "subplot",
                "species.abbr", "func.group", *BIOMASS, *DATES}
    biomass, biomass_schema = parse_csv(payloads["Biomass_data.csv"], required,
                                      "Biomass_data.csv")
    for frame, columns in ((traits, ("species", "species.abbr")),
                           (biomass, ("plot", "treatment", "subplot.type", "subplot",
                                      "species.abbr", "func.group"))):
        for column in columns:
            require(not bool(frame[column].isin(MISSING).any()), f"{column}: missing identifiers")
            require(bool(frame[column].eq(frame[column].str.strip()).all()),
                    f"{column}: surrounding whitespace requires an explicit parsing amendment")
    require(not traits["species.abbr"].duplicated().any(), "Duplicated trait species keys")
    traits["SLA"] = numeric_column(traits, "SLA", missing_ok=True)
    traits["MRD"] = numeric_column(traits, "MRD", missing_ok=True)
    cohort = traits.loc[traits["SLA"].notna()].copy()
    require(len(cohort) == 32, f"Source-author SLA cohort has {len(cohort)} species, expected 32")
    require(bool((np.isfinite(cohort["MRD"]) & (cohort["MRD"] > 0)).all()),
            "All 32 SLA-cohort species must have positive finite MRD; do not change cohort")
    require(set(biomass["treatment"]) == set(TREATMENTS), "Unexpected biomass treatment set")
    require(set(biomass["subplot.type"]) == set(HABITATS), "Unexpected habitat types")
    require(not biomass.duplicated(["plot", "species.abbr"]).any(),
            "Duplicate plot × species rows; no averaging or silent de-duplication")
    require(set(biomass["species.abbr"]).issubset(set(traits["species.abbr"])),
            "Biomass contains species absent from trait table")
    biomass["drought.length"] = numeric_column(biomass, "drought.length")
    require(bool(biomass["drought.length"].eq(biomass["treatment"].map(DURATIONS)).all()),
            "Treatment-duration mapping contradicts the frozen protocol")
    require(bool(biomass.groupby("plot")["treatment"].nunique().eq(1).all()),
            "An irrigation plot maps to multiple treatments")
    require(bool(biomass.groupby("subplot")[["plot", "subplot.type"]]
                 .nunique().eq(1).all().all()), "A subplot maps to multiple plots or habitats")
    for treatment in TREATMENTS:
        require(biomass.loc[biomass["treatment"].eq(treatment), "plot"].nunique() == 3,
                f"{treatment}: expected three irrigation plots")
    for plot, block in biomass.groupby("plot", sort=True):
        require(set(block["subplot.type"]) == set(HABITATS), f"Plot {plot}: missing habitat")
        require(bool(block.groupby("subplot.type")["subplot"].nunique().eq(1).all()),
                f"Plot {plot}: multiple subplots for a habitat")
    data = biomass.loc[biomass["species.abbr"].isin(cohort["species.abbr"])].copy()
    expected_species = set(cohort["species.abbr"])
    for plot, block in data.groupby("plot", sort=True):
        require(set(block["species.abbr"]) == expected_species,
                f"Plot {plot}: incomplete source-author cohort")
    require(data["plot"].nunique() == 12, "Retained cohort does not cover all 12 biomass plots")
    membership = data.groupby("species.abbr")[["subplot.type", "func.group"]].nunique()
    require(bool(membership.eq(1).all().all()), "Species habitat/function assignments differ across plots")
    require(set(data["subplot.type"]) == set(HABITATS), "A habitat has no retained species")
    for column in BIOMASS:
        data[column] = numeric_column(data, column)
        require(bool(data[column].ge(0).all()), f"{column}: negative biomass")
    for column, expected_year, months in zip(DATES, (2021, 2021, 2021, 2022),
                                             ((6,), (7, 8), (9,), (6,))):
        parsed = pd.to_datetime(data[column], format="%Y-%m-%d", errors="coerce")
        require(not parsed.isna().any(), f"{column}: missing or invalid ISO dates")
        require(bool((parsed.dt.year.eq(expected_year) & parsed.dt.month.isin(months)).all()),
                f"{column}: dates contradict the published harvest calendar")
        data[column] = parsed.dt.strftime("%Y-%m-%d")
    require(bool((data[list(DATES)].to_numpy()[:, 1:]
                  > data[list(DATES)].to_numpy()[:, :-1]).all()), "Harvest dates are not strictly ordered")
    data = data.sort_values(["treatment", "plot", "subplot.type", "species.abbr"],
                            kind="stable").reset_index(drop=True)
    cohort = cohort.merge(data[["species.abbr", "subplot.type", "func.group"]].drop_duplicates(),
                          on="species.abbr", validate="one_to_one")
    cohort = cohort.sort_values("species.abbr", kind="stable").reset_index(drop=True)
    cohort_names = list(cohort["species.abbr"])
    audit = {
        "schemas": {"Species_traits_data.csv": trait_schema, "Biomass_data.csv": biomass_schema},
        "cohort_definition": "32 species with nonmissing finite SLA; all must have MRD > 0",
        "cohort_species": cohort_names,
        "cohort_species_sha256": sha256(("\n".join(cohort_names) + "\n").encode("utf-8")),
        "retained_rows": len(data),
        "plot_ids": {t: sorted(data.loc[data["treatment"].eq(t), "plot"].unique().tolist())
                     for t in TREATMENTS},
        "plot_counts": {t: int(data.loc[data["treatment"].eq(t), "plot"].nunique())
                        for t in TREATMENTS},
        "habitat_species_counts": {h: int(cohort["subplot.type"].eq(h).sum()) for h in HABITATS},
        "harvest_dates": {h: sorted(data[d].unique().tolist()) for h, d in zip(HARVESTS, DATES)},
        "missing_or_duplicate_imputation": "none",
    }
    return data, cohort, audit


def aggregate_plot_yields(data: pd.DataFrame) -> tuple[dict[str, np.ndarray], dict[str, list[str]]]:
    """Each array is whole plots × (equal-habitat overall, four habitats) × harvests."""
    totals = data.groupby(["treatment", "plot", "subplot.type"], sort=True)[list(BIOMASS)].sum()
    arrays, plot_ids = {}, {}
    for treatment in TREATMENTS:
        plot_ids[treatment] = sorted(data.loc[data["treatment"].eq(treatment), "plot"].unique().tolist())
        habitat_yields = np.array([[totals.loc[(treatment, plot, habitat)].to_numpy(dtype=float)
                                    for habitat in HABITATS] for plot in plot_ids[treatment]]) / AREA_M2
        arrays[treatment] = np.concatenate((habitat_yields.mean(axis=1, keepdims=True),
                                            habitat_yields), axis=1)
    return arrays, plot_ids


def budgets(control: np.ndarray, drought: np.ndarray) -> np.ndarray:
    loss = (control[..., :3] - drought[..., :3]).sum(axis=-1)
    surplus = drought[..., 3] - control[..., 3]
    residual = (control - drought).sum(axis=-1)
    return np.stack((loss, surplus, residual), axis=-1)


def bootstrap_plot_means(arrays: dict[str, np.ndarray], *, n_boot=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    draws, means = {}, {}
    for treatment in TREATMENTS:
        n = len(arrays[treatment])
        draws[treatment] = rng.integers(0, n, size=(n_boot, n))
        means[treatment] = arrays[treatment][draws[treatment]].mean(axis=1)
    return means, draws


def ratio_summary(point: np.ndarray, draws: np.ndarray) -> dict:
    valid = draws[:, 0] > 0
    fraction = float(valid.mean())
    resolved = bool(point[0] > 0 and fraction >= 0.95)
    result = {"status": "resolved" if resolved else "unresolved_denominator",
              "point": None, "conditional_95_range": None,
              "positive_denominator_draws": int(valid.sum()),
              "positive_denominator_fraction": fraction,
              "range_condition": "bootstrap loss > 0; ratio not clipped"}
    if resolved:
        result["point"] = float(point[1] / point[0])
        result["conditional_95_range"] = np.quantile(draws[valid, 1] / draws[valid, 0],
                                                    [0.025, 0.975]).tolist()
    return result


def analyse(data: pd.DataFrame, cohort: pd.DataFrame, audit: dict) -> tuple[dict, dict[str, pd.DataFrame]]:
    arrays, plot_ids = aggregate_plot_yields(data)
    means = {t: a.mean(axis=0) for t, a in arrays.items()}
    boot_means, indices = bootstrap_plot_means(arrays)
    records, harvest_records, plot_records, species_records = [], [], [], []
    closure_errors = []
    names = cohort.set_index("species.abbr")["species"].to_dict()
    for treatment in TREATMENTS:
        for p, plot in enumerate(plot_ids[treatment]):
            for s, scope in enumerate(SCOPES):
                for h, harvest in enumerate(HARVESTS):
                    plot_records.append({"treatment": treatment, "plot": plot, "scope": scope,
                                         "harvest": harvest, "retained_yield_g_m2": float(arrays[treatment][p, s, h])})
    for treatment in TREATMENTS[1:]:
        point = budgets(means["t0"], means[treatment])
        draw = budgets(boot_means["t0"], boot_means[treatment])
        closure_errors.extend((float(np.max(np.abs(point[:, 2] - (point[:, 0] - point[:, 1])))),
                               float(np.max(np.abs(draw[:, :, 2] - (draw[:, :, 0] - draw[:, :, 1]))))))
        for s, scope in enumerate(SCOPES):
            record = {"treatment": treatment, "drought_days": DURATIONS[treatment], "scope": scope,
                      "units": "g dry matter / m2", "n_control_plots": 3, "n_drought_plots": 3}
            for k, label in enumerate(("L_2021_deficit", "P_next_summer_surplus", "R_four_harvest_deficit")):
                record[label] = {"point": float(point[s, k]),
                                 "conditional_95_range": np.quantile(draw[:, s, k], [0.025, 0.975]).tolist()}
            record["offset_P_over_L"] = ratio_summary(point[s], draw[:, s])
            record["bootstrap_sign_fractions_descriptive_only"] = {
                "P_positive": float(np.mean(draw[:, s, 1] > 0)),
                "R_positive": float(np.mean(draw[:, s, 2] > 0)),
                "P_and_R_positive": float(np.mean((draw[:, s, 1] > 0) & (draw[:, s, 2] > 0))),
            }
            records.append(record)
            for h, harvest in enumerate(HARVESTS):
                harvest_records.append({"treatment": treatment, "scope": scope, "harvest": harvest,
                                        "control_mean_g_m2": float(means["t0"][s, h]),
                                        "drought_mean_g_m2": float(means[treatment][s, h]),
                                        "drought_minus_control_g_m2": float(means[treatment][s, h] - means["t0"][s, h])})
        for species in audit["cohort_species"]:
            rows = data.loc[data["species.abbr"].eq(species)]
            control = rows.loc[rows["treatment"].eq("t0"), list(BIOMASS)].mean().to_numpy() / AREA_M2
            drought = rows.loc[rows["treatment"].eq(treatment), list(BIOMASS)].mean().to_numpy() / AREA_M2
            balance = budgets(control, drought)
            record = {"treatment": treatment, "species.abbr": species, "species": names[species],
                      "habitat": rows["subplot.type"].iloc[0], "units": "g dry matter / habitat m2",
                      "L_2021_deficit": float(balance[0]), "P_next_summer_surplus": float(balance[1]),
                      "R_four_harvest_deficit": float(balance[2])}
            record.update({f"{arm}_{harvest}": float(values[h])
                           for arm, values in (("control", control), ("drought", drought))
                           for h, harvest in enumerate(HARVESTS)})
            species_records.append(record)
    max_error = max(closure_errors)
    scale = max(1.0, max(float(np.max(np.abs(a))) for a in arrays.values()))
    require(max_error <= 1e-10 * scale, "Additive budget closure failed")
    result = {
        "analysis": "kunzi_observed_harvest_balance_v1", "analysis_performed": True,
        "protocol": PROTOCOL, "status": "completed_exploratory",
        "source_doi": "10.5061/dryad.5mkkwh7g4", "source_version_id": 333693,
        "target": "Source-author 32-species retained-cohort harvested yield; not full-community NPP",
        "area_per_habitat_m2": AREA_M2, "overall_weight_per_habitat": 0.25,
        "audit": {**audit, "max_abs_budget_closure_error": max_error},
        "bootstrap": {"draws": N_BOOT, "seed": SEED, "unit": "unpaired irrigation plot within treatment",
                      "control_draws_shared_across_comparisons": True,
                      "all_habitats_species_harvests_kept_together": True,
                      "index_hash_format": "C-order little-endian int64, zero-based sorted plot indices",
                      "index_sha256": {t: sha256(i.astype("<i8").tobytes()) for t, i in indices.items()}},
        "interpretation_limits": [
            "Three plots per arm at one site: percentile ranges are conditional small-sample descriptions.",
            "Sign fractions are neither p values nor posterior probabilities nor tests of a mechanism.",
            "h4 is next-summer harvested yield; its accumulation interval includes some drought time.",
            "Four observed harvests do not measure full two-year production or ecosystem carbon balance.",
            "A nonsignificant h4 contrast does not establish equivalence or full recovery.",
            "Root depths are compiled; neighbour identity was not experimentally varied.",
            "Habitat and species components are descriptive and are not independent irrigation replicates.",
        ],
        "comparisons": records,
    }
    tables = {
        "kunzi_harvest_balance_cohort.csv": cohort,
        "kunzi_harvest_balance_plot_harvests.csv": pd.DataFrame(plot_records),
        "kunzi_harvest_balance_harvest_contrasts.csv": pd.DataFrame(harvest_records),
        "kunzi_harvest_balance_species_descriptive.csv": pd.DataFrame(species_records),
        "kunzi_harvest_balance_input_dates.csv": data[["treatment", "plot", "subplot", "subplot.type",
                                                       "species.abbr", *DATES]],
    }
    return result, tables


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        if any(args.output_dir.iterdir()):
            raise AnalysisGateError("Output directory must be empty; existing files were not changed")
    except (OSError, AnalysisGateError) as exc:
        print(json.dumps({"status": "blocked_output_directory", "analysis_performed": False,
                          "reason": str(exc), "output_dir": str(args.output_dir)}))
        return 4
    receipt_path = args.output_dir / "kunzi_harvest_balance_receipt.json"
    audit, payloads = verify_sources(args.source_dir)
    receipt = {
        "analysis": "kunzi_observed_harvest_balance_v1", "protocol": PROTOCOL,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "analysis_performed": False, "empirical_analyses_executed": 0,
        "status": "blocked_source", "inputs": audit, "artifacts": [],
        "software": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__},
    }
    if len(payloads) != len(EXPECTED_INPUTS):
        receipt["reason"] = "All four original byte counts and SHA256 values must match before CSV parsing."
        write_json(receipt_path, receipt)
        print(json.dumps({"status": receipt["status"], "analysis_performed": False,
                          "receipt": str(receipt_path)}))
        return 2
    try:
        data, cohort, schema_audit = validate_cohort(payloads)
        result, tables = analyse(data, cohort, schema_audit)
    except (AnalysisGateError, UnicodeError, pd.errors.ParserError) as exc:
        receipt.update(status="blocked_schema_or_design", reason=str(exc))
        write_json(receipt_path, receipt)
        print(json.dumps({"status": receipt["status"], "analysis_performed": False,
                          "reason": str(exc), "receipt": str(receipt_path)}))
        return 3
    result["verified_inputs"] = audit
    result_path = args.output_dir / "kunzi_harvest_balance_v1.json"
    write_json(result_path, result)
    for filename, table in tables.items():
        table.to_csv(args.output_dir / filename, index=False, lineterminator="\n")
    receipt.update(status="completed_exploratory", analysis_performed=True, empirical_analyses_executed=1,
                   artifacts=[result_path.name, *tables.keys()], audit=result["audit"])
    write_json(receipt_path, receipt)
    print(json.dumps({"status": receipt["status"], "analysis_performed": True,
                      "receipt": str(receipt_path), "result": str(result_path)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
