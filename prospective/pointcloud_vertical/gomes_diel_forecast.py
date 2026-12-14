"""V7 frozen, within-campaign prediction of recorded above-canopy shares.

Run synthetic numerical checks only:
    python gomes_diel_forecast.py --self-check

After freezing this implementation and V7_PROTOCOL.md, run:
    python gomes_diel_forecast.py --input /path/to/recording_checked/paired_windows.csv.gz

Inputs are the exact archived consistency subset, not raw flight positions.
No remote requests, source mutations, count-weighted trial likelihood, or tuning.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import platform
import scipy

import numpy as np
from scipy.linalg import helmert
from scipy.optimize import minimize
from scipy.special import expit


INPUT_SHA256 = "7cb3f164ae6b8561cb66da3fed29c88cd7823b0547ee32078dbc75d4bd3cafed"
ROSTER = (
    "cormura_brevirostris", "myotis_riparius", "peropteryx_kappleri",
    "peropteryx_macrotis", "saccopteryx_bilineata", "saccopteryx_leptura",
)
NIGHTS = tuple(f"2018-04-{day:02d}" for day in range(10, 19))
LAMBDAS = (0.01, 0.003, 0.03)
MODELS = ("M0", "M1", "M2")
GRADIENT_TOLERANCE = 1e-6


def expect(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def integer(value):
    x = float(value)
    expect(np.isfinite(x) and x >= 0 and x.is_integer(), f"Invalid count: {value}")
    return int(x)


def hierarchical_weights(rows):
    """Equal night -> tower -> taxon -> eligible hour, sum exactly one."""
    expect(bool(rows), "Cannot weight empty rows")
    nights = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list)))
    for i, row in enumerate(rows):
        nights[row["date"]][row["station"]][row["species"]].append(i)
    weights = np.zeros(len(rows), dtype=float)
    for towers in nights.values():
        for species in towers.values():
            for indices in species.values():
                weights[indices] = 1.0 / (len(nights) * len(towers) * len(species) * len(indices))
    expect(np.all(weights > 0) and abs(float(weights.sum()) - 1) < 1e-12, "Bad hierarchical weights")
    return weights


def load_inputs(input_path, readback_path):
    data = input_path.read_bytes()
    expect(sha256(data) == INPUT_SHA256, "Corrected source SHA256 mismatch")
    readback_bytes = readback_path.read_bytes()
    readback = json.loads(readback_bytes)
    expect(readback.get("status") == "EXACT_INDEPENDENT_INPUT_REPLAY", "Independent input replay not passed")
    expect(readback.get("corrected_value_checks") == 2976, "Independent replay check count differs")
    expect(readback.get("maximum_absolute_count_difference") == 0, "Independent replay differs")
    expect(readback["inputs"]["recording_checked/paired_windows.csv.gz"]["sha256"] == INPUT_SHA256,
           "Independent replay refers to a different input")
    rows, seen = [], set()
    for row in csv.DictReader(io.StringIO(gzip.decompress(data).decode("utf-8-sig"))):
        if row["landscape"] != "Nouragues":
            continue
        expect(row["species"] in ROSTER and row["date"] in NIGHTS, "Unexpected species/night")
        hour = integer(row["hour"])
        expect(hour in set(range(19, 24)) | set(range(6)), "Unexpected clock hour")
        expect(row["station"] in ("green", "red"), "Unexpected tower")
        key = (row["date"], row["station"], row["species"], hour)
        expect(key not in seen, "Duplicate species-tower-night-hour")
        seen.add(key)
        low, high = integer(row["low"]), integer(row["high"])
        u = (((hour - 18) % 24) - 6) / 5
        rows.append({"date": row["date"], "station": row["station"], "species": row["species"],
                     "hour": hour, "low": low, "high": high, "n": low + high,
                     "y": high / (low + high) if low + high else None,
                     "u": u, "v": (3 * u * u - 1) / 2})
    expect(len(rows) == 744 and len({(r["date"], r["station"], r["hour"]) for r in rows}) == 124,
           "Expected six labels x 124 paired hours")
    expect({r["species"] for r in rows} == set(ROSTER) and {r["date"] for r in rows} == set(NIGHTS),
           "Source roster/night support differs")
    rows.sort(key=lambda r: (r["date"], r["station"], r["species"], r["hour"]))
    audit = {"rows": len(rows), "positive_total_rows": sum(r["n"] > 0 for r in rows),
             "zero_total_rows": sum(r["n"] == 0 for r in rows), "nights": list(NIGHTS),
             "species": list(ROSTER), "paired_hours": 124,
             "input_sha256": sha256(data), "input_readback_sha256": sha256(readback_bytes)}
    return rows, audit


def prepare_fold(rows, train_dates, test_dates, fold_id):
    expect(not (set(train_dates) & set(test_dates)), "Training and test nights overlap")
    train_all = [r for r in rows if r["date"] in train_dates]
    test_all = [r for r in rows if r["date"] in test_dates]
    census = {}
    for species in ROSTER:
        positive = [r for r in train_all if r["species"] == species and r["n"] > 0]
        total = sum(r["n"] for r in positive)
        active_nights = sorted({r["date"] for r in positive})
        census[species] = {"paired_passes": total, "positive_hours": len(positive),
                           "active_nights": active_nights,
                           "eligible": total >= 20 and len(active_nights) >= 3}
    species = sorted(s for s, record in census.items() if record["eligible"])
    train = [r for r in train_all if r["n"] > 0 and r["species"] in species]
    cells = sorted({(r["species"], r["station"]) for r in train})
    test = [r for r in test_all if r["n"] > 0 and r["species"] in species
            and (r["species"], r["station"]) in cells]
    report = {"fold": fold_id, "train_dates": sorted(train_dates), "test_dates": sorted(test_dates),
              "training_census": census, "training_roster": species,
              "training_cells": [{"species": s, "station": tower} for s, tower in cells],
              "train_all_rows": len(train_all), "train_positive_rows": len(train),
              "test_all_rows": len(test_all), "test_zero_total_rows": sum(r["n"] == 0 for r in test_all),
              "test_excluded_label_rows": sum(r["n"] > 0 and r["species"] not in species for r in test_all),
              "test_excluded_cell_rows": sum(r["n"] > 0 and r["species"] in species
                  and (r["species"], r["station"]) not in cells for r in test_all),
              "test_scored_rows": len(test), "test_scored_species": sorted({r["species"] for r in test})}
    return train, test, species, cells, report


def design(rows, species, cells, model):
    species_index = {s: i for i, s in enumerate(species)}
    cell_index = {cell: i for i, cell in enumerate(cells)}
    S, C = len(species), len(cells)
    expect(S > 0 and C > 0, "Empty model roster")
    contrast = np.sqrt(S) * helmert(S, full=False).T
    columns = ["a:" + s + ":" + tower for s, tower in cells]
    if model != "M0":
        columns += ["b1:u", "b2:v"]
    if model == "M2":
        columns += [f"d_contrast:{i}" for i in range(S - 1)]
    X = np.zeros((len(rows), len(columns)))
    for i, row in enumerate(rows):
        X[i, cell_index[(row["species"], row["station"])]] = 1
        if model != "M0":
            X[i, C:C + 2] = [row["u"], row["v"]]
        if model == "M2":
            X[i, C + 2:] = row["u"] * contrast[species_index[row["species"]]]
    penalty = np.ones(len(columns))
    penalty[:C] = 1.0 / C
    return X, penalty, contrast, columns


def objective(theta, X, y, weights, penalty, lam):
    eta = X @ theta
    data_loss = np.dot(weights, np.logaddexp(0, eta) - y * eta)
    value = data_loss + 0.5 * lam * np.dot(penalty, theta * theta)
    gradient = X.T @ (weights * (expit(eta) - y)) + lam * penalty * theta
    return float(value), gradient


def fit_model(train, test, species, cells, model, lam):
    X, penalty, contrast, columns = design(train, species, cells, model)
    XT, test_penalty, _, test_columns = design(test, species, cells, model)
    expect(columns == test_columns and np.array_equal(penalty, test_penalty), "Train/test design mismatch")
    y = np.array([r["y"] for r in train])
    weights = hierarchical_weights(train)
    fit = minimize(objective, np.zeros(X.shape[1]), args=(X, y, weights, penalty, lam),
                   method="L-BFGS-B", jac=True,
                   options={"gtol": 1e-10, "ftol": 1e-14, "maxiter": 5000, "maxls": 50})
    value, gradient = objective(fit.x, X, y, weights, penalty, lam)
    grad_max = float(np.max(np.abs(gradient)))
    converged = bool(fit.success and np.all(np.isfinite(fit.x)) and np.isfinite(value)
                     and grad_max <= GRADIENT_TOLERANCE)
    C = len(cells)
    slopes = contrast @ fit.x[C + 2:] if model == "M2" else np.zeros(len(species))
    train_eta = X @ fit.x
    report = {
        "converged": converged, "optimizer_success": bool(fit.success),
        "optimizer_status": int(fit.status), "message": str(fit.message),
        "iterations": int(fit.nit), "function_evaluations": int(fit.nfev),
        "gradient_evaluations": int(fit.njev), "max_abs_gradient": grad_max,
        "gradient_tolerance": GRADIENT_TOLERANCE,
        "objective": value, "train_weighted_cross_entropy": float(np.dot(weights,
            np.logaddexp(0, train_eta) - y * train_eta)),
        "penalty_value": float(0.5 * lam * np.dot(penalty, fit.x * fit.x)),
        "training_weight_sum": float(weights.sum()), "parameter_count": int(len(fit.x)),
        "columns": columns, "coefficients": fit.x.tolist(), "penalty_diagonal": penalty.tolist(),
        "intercepts": [{"species": s, "station": tower, "value": float(fit.x[i])}
                       for i, (s, tower) in enumerate(cells)],
        "b1": float(fit.x[C]) if model != "M0" else 0.0,
        "b2": float(fit.x[C + 1]) if model != "M0" else 0.0,
        "species_slopes": {s: float(slopes[i]) for i, s in enumerate(species)},
        "species_slope_sum": float(slopes.sum()),
    }
    return report, XT @ fit.x


def score_rows(rows):
    if not rows:
        return None
    weights = hierarchical_weights(rows)
    losses = {m: float(np.dot(weights, [r["loss_" + m] for r in rows])) for m in MODELS}
    absolute = {m: float(np.dot(weights, [r["absolute_error_" + m] for r in rows])) for m in MODELS}
    return {"rows": len(rows), "nights": len({r["date"] for r in rows}),
            "labels": len({r["species"] for r in rows}), "loss": losses, "absolute_share_error": absolute,
            "gain_M1_minus_M2": losses["M1"] - losses["M2"],
            "gain_M0_minus_M1": losses["M0"] - losses["M1"],
            "gain_M0_minus_M2": losses["M0"] - losses["M2"]}


def summarize(rows, primary, fit_stops):
    if not rows:
        return {"status": "SUPPORT_STOP", "score": None, "primary_criterion": False if primary else None,
                "fit_stops": fit_stops}
    dates, species = sorted({r["date"] for r in rows}), sorted({r["species"] for r in rows})
    score = score_rows(rows)
    by_night = {d: score_rows([r for r in rows if r["date"] == d]) for d in dates}
    by_label = {s: score_rows([r for r in rows if r["species"] == s]) for s in species}
    delete_night = {d: score_rows([r for r in rows if r["date"] != d]) for d in dates}
    delete_label = {s: score_rows([r for r in rows if r["species"] != s]) for s in species}
    support = len(dates) >= 7 and len(species) >= 5 and all(r["labels"] >= 3 for r in by_night.values())
    positive_nights = sum(r["gain_M1_minus_M2"] > 0 for r in by_night.values())
    deletion = list(delete_night.values()) + list(delete_label.values())
    deletion_positive = all(r is not None and r["gain_M1_minus_M2"] > 0 for r in deletion)
    criterion = (not fit_stops and support and score["gain_M1_minus_M2"] > 0
                 and 3 * positive_nights >= 2 * len(dates) and deletion_positive)
    return {"status": "FIT_STOP" if fit_stops else "SUPPORT_STOP" if primary and not support else "SCORED",
            "score": score, "per_night": by_night, "per_label": by_label,
            "leave_one_night_reaggregation": delete_night,
            "leave_one_label_reaggregation": delete_label,
            "primary_support_applicable": primary, "primary_support_pass": support if primary else None,
            "primary_criterion": bool(criterion) if primary else None,
            "positive_nights": positive_nights, "scored_nights": len(dates),
            "all_deletion_gains_positive": deletion_positive, "fit_stops": fit_stops}


def evaluate_strategy(rows, lam, strategy):
    primary = strategy == "leave_one_night_out"
    splits = [("hold_" + d, set(NIGHTS) - {d}, {d}) for d in NIGHTS] if primary else [
        ("train_10_15_test_16_18", set(NIGHTS[:6]), set(NIGHTS[6:]))]
    predictions, folds, fit_stops = [], [], []
    for fold_id, train_dates, test_dates in splits:
        train, test, species, cells, report = prepare_fold(rows, train_dates, test_dates, fold_id)
        folds.append(report)
        if not train or not test:
            report["status"] = "NO_SCORABLE_ROWS"
            report["models"] = {}
            continue
        report["models"], logits = {}, {}
        for model in MODELS:
            model_report, eta = fit_model(train, test, species, cells, model, lam)
            report["models"][model], logits[model] = model_report, eta
        if not all(r["converged"] for r in report["models"].values()):
            report["status"] = "FIT_STOP"
            fit_stops.append(fold_id)
            continue
        report["status"] = "SCORED"
        fold_weights = hierarchical_weights(test)
        held = []
        for i, row in enumerate(test):
            out = dict(row, strategy=strategy, fold=fold_id, ridge_lambda=lam,
                       fold_weight=float(fold_weights[i]))
            for model in MODELS:
                eta = float(logits[model][i])
                prob = float(expit(eta))
                out["logit_" + model], out["p_" + model] = eta, prob
                out["loss_" + model] = float(np.logaddexp(0, eta) - row["y"] * eta)
                out["absolute_error_" + model] = abs(prob - row["y"])
            held.append(out)
        report["score"] = score_rows(held)
        predictions.extend(held)
    if predictions:
        for row, weight in zip(predictions, hierarchical_weights(predictions)):
            row["strategy_weight"] = float(weight)
    return {"folds": folds, "summary": summarize(predictions, primary, fit_stops)}, predictions


def numerical_self_checks():
    basis_errors, gradient_errors = [], []
    for S in (1, 2, 6):
        Q = np.sqrt(S) * helmert(S, full=False).T
        theta = np.linspace(-0.3, 0.4, S - 1)
        d = Q @ theta
        basis_errors += [abs(float(d.sum())), abs(float(np.mean(d * d) - theta @ theta))]
        if S > 1:
            basis_errors.append(float(np.max(np.abs(Q.T @ Q - S * np.eye(S - 1)))))
    mock = []
    for date, tower, species, hours in [("a", "red", "x", [19, 20]), ("a", "red", "y", [21]),
                                      ("a", "green", "x", [22]), ("b", "red", "y", [19, 23, 2])]:
        for hour in hours:
            u = (((hour - 18) % 24) - 6) / 5
            mock.append({"date": date, "station": tower, "species": species,
                         "hour": hour, "u": u, "v": (3 * u * u - 1) / 2})
    weights = hierarchical_weights(mock)
    expected = np.array([0.0625, 0.0625, 0.125, 0.25, 1 / 6, 1 / 6, 1 / 6])
    weight_error = float(np.max(np.abs(weights - expected)))
    species, cells = sorted({r["species"] for r in mock}), sorted({(r["species"], r["station"]) for r in mock})
    y = np.array([0, 0.2, 0.7, 1, 0.4, 0.8, 0.3])
    for model in MODELS:
        X, penalty, _, _ = design(mock, species, cells, model)
        theta = np.linspace(-0.2, 0.3, X.shape[1])
        _, grad = objective(theta, X, y, weights, penalty, 0.01)
        finite = np.zeros(len(theta))
        for i in range(len(theta)):
            plus, minus = theta.copy(), theta.copy()
            plus[i] += 1e-6
            minus[i] -= 1e-6
            finite[i] = (objective(plus, X, y, weights, penalty, 0.01)[0]
                         - objective(minus, X, y, weights, penalty, 0.01)[0]) / 2e-6
        gradient_errors.append(float(np.max(np.abs(grad - finite))))
    expect(max(basis_errors) < 1e-12 and weight_error < 1e-12 and max(gradient_errors) < 2e-8,
           "Synthetic basis/weight/gradient check failed")
    return {"status": "PASS", "empirical_data_used": False, "basis_max_error": max(basis_errors),
            "hierarchical_weight_max_error": weight_error, "gradient_max_error": max(gradient_errors)}


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--readback", type=Path, default=here / "V7_INPUT_READBACK.json")
    parser.add_argument("--output-dir", "--out-dir", dest="out_dir", type=Path, default=here)
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args()
    numeric = numerical_self_checks()
    if args.self_check:
        print(json.dumps(numeric))
        return
    if args.input is None:
        parser.error("--input requires the corrected paired_windows.csv.gz file")
    rows, input_audit = load_inputs(args.input, args.readback)
    result = {"status": "COMPLETE", "protocol": "V7_PROTOCOL.md",
              "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
              "code_sha256": sha256(Path(__file__).read_bytes()),
              "protocol_sha256": sha256((here / "V7_PROTOCOL.md").read_bytes()),
              "input_audit": input_audit, "numeric_self_checks": numeric,
              "primary_lambda": 0.01, "penalties": list(LAMBDAS), "arms": [],
              "interpretation": "Recorded conditional stratum allocation; same campaign; no LiDAR or continuous-height inference."}
    try:
        result["execution_commit"] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=here, text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        result["execution_commit"] = None
    predictions = []
    for lam in LAMBDAS:
        arm = {"lambda": lam, "primary_penalty": lam == 0.01, "strategies": {}}
        for strategy in ("leave_one_night_out", "chronological"):
            evaluation, held = evaluate_strategy(rows, lam, strategy)
            arm["strategies"][strategy] = evaluation
            predictions.extend(held)
            if evaluation["summary"].get("fit_stops"):
                result["status"] = "FIT_STOP"
        result["arms"].append(arm)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    prediction_path = args.out_dir / "V7_HELD_PREDICTIONS.csv"
    fields = ["ridge_lambda", "strategy", "fold", "date", "station", "species", "hour", "low", "high", "n", "y",
              "u", "v", "fold_weight", "strategy_weight"]
    fields += [prefix + model for model in MODELS for prefix in ("logit_", "p_", "loss_", "absolute_error_")]
    with prediction_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(predictions)
    result["prediction_rows"] = len(predictions)
    result["predictions_sha256"] = sha256(prediction_path.read_bytes())
    (args.out_dir / "V7_RESULT.json").write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    primary = result["arms"][0]["strategies"]["leave_one_night_out"]["summary"]
    print(json.dumps({"status": result["status"], "prediction_rows": len(predictions),
                      "primary": {key: primary.get(key) for key in (
                          "status", "score", "primary_support_pass", "primary_criterion",
                          "positive_nights", "scored_nights", "all_deletion_gains_positive")}},
                     ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
