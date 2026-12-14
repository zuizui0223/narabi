"""Independent V8 mask geometry and saved-draw readback.

No production point-cloud or score modules are imported. Connected components
use an explicit six-neighbour breadth-first traversal rather than scipy.label.
The saved masks are the starting point: this does not validate source acquisition,
ground normalization, return selection, or the generation of each null mask.
"""
from __future__ import annotations
import argparse
from collections import deque
import hashlib
import json
import math
from pathlib import Path
import statistics
import numpy as np
from scipy.ndimage import distance_transform_edt

SHAPE = (28, 28, 15)
CORE = (slice(4, 24), slice(4, 24), slice(1, 11))
TOL = 1e-10
KEYS = ("C_A", "C_L", "C_K", "C_W")


def components(mask):
    """Scan-order labels on face-adjacent true cells, independently implemented."""
    shape = mask.shape
    nx, ny, nz = shape
    sy, sx = nz, ny * nz
    active = mask.ravel(order="C")
    labels = np.zeros(active.size, dtype=np.int32)
    number = 0
    for original in np.flatnonzero(active):
        original = int(original)
        if labels[original]:
            continue
        number += 1
        labels[original] = number
        queue = deque([original])
        while queue:
            at = queue.popleft()
            x, remain = divmod(at, sx)
            y, z = divmod(remain, sy)
            neighbours = []
            if x: neighbours.append(at - sx)
            if x + 1 < nx: neighbours.append(at + sx)
            if y: neighbours.append(at - sy)
            if y + 1 < ny: neighbours.append(at + sy)
            if z: neighbours.append(at - 1)
            if z + 1 < nz: neighbours.append(at + 1)
            for nxt in neighbours:
                if active[nxt] and not labels[nxt]:
                    labels[nxt] = number
                    queue.append(nxt)
    return labels.reshape(shape), number


def gap(profile):
    """Preference gap using scalar summations, in metres."""
    weights = [float(v) for v in profile]
    if not sum(weights):
        return None
    heights = [(j + 0.5) * 2.0 / 20.0 for j in range(len(weights))]
    means = []
    for beta in (-2.0, 2.0):
        tilted = [a * math.exp(beta * h) for a, h in zip(weights, heights)]
        means.append(math.fsum(w * h for w, h in zip(tilted, heights)) /
                     math.fsum(tilted))
    return 20.0 * (means[1] - means[0])


def supported(profile):
    return sum(profile) >= 20 and sum(v > 0 for v in profile) >= 3


def largest_profile(labels):
    ids, counts = np.unique(labels[labels > 0], return_counts=True)
    if not len(ids):
        return [0] * labels.shape[2]
    winner = int(ids[np.argmax(counts)])
    return (labels == winner).sum(axis=(0, 1)).tolist()


def geometry(mask):
    full_labels, _ = components(mask)
    core = mask[CORE]
    core_labels = full_labels[CORE]
    isolated_labels, _ = components(core)
    a = core.sum(axis=(0, 1)).tolist()
    l = largest_profile(core_labels)
    k = largest_profile(isolated_labels)
    profiles = []
    for ident in np.unique(core_labels[core]):
        if ident:
            profiles.append((core_labels == ident).sum(axis=(0, 1)).tolist())
    total = sum(a)
    w = (math.fsum(sum(p) * gap(p) for p in profiles) / total
         if total else None)
    return {
        "A": a, "L": l, "K": k, "W": w,
        "ncomp": len(profiles),
        "largest_share": sum(l) / total if total else None,
        "component_profiles": profiles,
    }


def observed(occ, dom):
    candidate = dom & ~occ
    distance = distance_transform_edt(
        np.pad(candidate, ((1, 1),) * 3, mode="constant", constant_values=False),
        sampling=(2.0, 2.0, 2.0),
    )[1:-1, 1:-1, 1:-1]
    eligible = {0: candidate, 2: candidate & (distance > 2.0)}
    geom = {r: geometry(m) for r, m in eligible.items()}
    scores = {}
    for key in ("A", "L", "K"):
        if all(supported(geom[r][key]) for r in (0, 2)):
            scores["C_" + key] = gap(geom[2][key]) - gap(geom[0][key])
    if "C_A" in scores:
        scores["C_W"] = geom[2]["W"] - geom[0]["W"]
        for key in ("L", "K", "W"):
            if "C_" + key in scores:
                scores["D_" + key] = scores["C_" + key] - scores["C_A"]
    profiles = {str(r): {key: geom[r][key] for key in ("A", "L", "K")}
                for r in (0, 2)}
    aux = {str(r): {key: geom[r][key] for key in ("ncomp", "largest_share")}
           for r in (0, 2)}
    counts = {
        "core_occupied": int(occ[CORE].sum()),
        "core_domain": int(dom[CORE].sum()),
        "eligible0": int(eligible[0][CORE].sum()),
        "eligible2": int(eligible[2][CORE].sum()),
    }
    return scores, profiles, aux, counts, {
        str(r): geom[r]["component_profiles"] for r in (0, 2)
    }


def stats(values):
    vals = [float(v) for v in values if v is not None]
    return {
        "n": len(vals), "min": min(vals) if vals else None,
        "median": statistics.median(vals) if vals else None,
        "max": max(vals) if vals else None,
        "positive": sum(v > TOL for v in vals),
        "negative": sum(v < -TOL for v in vals),
        "ties": sum(abs(v) <= TOL for v in vals),
    }


def gate(summary):
    return bool(summary["n"] >= 10 and
                summary["positive"] / summary["n"] >= 0.75 and
                summary["median"] > 0)


class Checks:
    def __init__(self):
        self.n = 0
        self.errors = []
        self.max_error = 0.0
        self.geometry_arms = 0
        self.null_draw_values = 0
        self.observed_values = 0
        self.summary_values = 0

    def same(self, actual, expected, path):
        if isinstance(expected, dict):
            self.truth(isinstance(actual, dict), path + ":object")
            if not isinstance(actual, dict): return
            self.truth(set(actual) == set(expected), path + ":keys")
            for key in expected:
                if key in actual:
                    self.same(actual[key], expected[key], path + "." + str(key))
            return
        if isinstance(expected, (list, tuple)):
            self.truth(isinstance(actual, (list, tuple)), path + ":array")
            if not isinstance(actual, (list, tuple)): return
            self.truth(len(actual) == len(expected), path + ":length")
            for j, (a, e) in enumerate(zip(actual, expected)):
                self.same(a, e, path + "[" + str(j) + "]")
            return
        self.n += 1
        if isinstance(expected, bool) or expected is None or isinstance(expected, str):
            ok = actual == expected and (not isinstance(expected, bool) or isinstance(actual, bool))
        elif isinstance(expected, (int, float, np.number)):
            ok = isinstance(actual, (int, float, np.number)) and not isinstance(actual, bool)
            if ok:
                err = abs(float(actual) - float(expected))
                self.max_error = max(self.max_error, err)
                ok = math.isfinite(float(actual)) and err <= TOL
                if isinstance(expected, (int, np.integer)):
                    ok = ok and isinstance(actual, (int, np.integer))
        else:
            ok = actual == expected
        if not ok:
            self.errors.append({"path": path, "actual": actual, "expected": expected})

    def truth(self, condition, path):
        self.n += 1
        if not condition:
            self.errors.append({"path": path, "expected": True, "actual": False})


def verify_references(arm, rebuilt, check, path):
    occupied = arm["occupied"]
    check.same(occupied["observed_C_A"], rebuilt.get("C_A"), path + ".occupied.observed_C_A")
    mixing = bool(occupied["mix_basic"])
    chain = occupied["chain_diagnostics"]
    check.same(len(chain), 3, path + ".chain_count")
    if len(chain) == 3:
        mix_read = (all(d["hamming"]["max"] > 0 for d in chain) and
                    statistics.median(d["hamming"]["median"] for d in chain) > 0)
        check.same(mixing, mix_read, path + ".mix_basic")
    for mode in ("layer", "both"):
        entry = occupied[mode]
        draws = entry["draws"]
        check.same(len(draws), 99, path + ".occupied." + mode + ".draw_count")
        for j, value in enumerate(draws):
            check.truth(value is None or (isinstance(value, (int, float)) and math.isfinite(value)),
                        path + ".occupied." + mode + f".finite[{j}]")
        check.null_draw_values += len(draws)
        s = stats(draws)
        check.same(entry["null"], s, path + ".occupied." + mode + ".null")
        contrast = (rebuilt["C_A"] - s["median"] if "C_A" in rebuilt and
                    s["n"] >= 80 and (mode != "both" or mixing) else None)
        check.same(entry["contrast"], contrast, path + ".occupied." + mode + ".contrast")
    for j, d in enumerate(chain):
        values = occupied["both"]["draws"][j * 33:(j + 1) * 33]
        check.same(d["C_A"], stats(values), path + f".chain[{j}].C_A")
        check.truth(0 <= d["trade_fraction"] <= 1, path + f".chain[{j}].trade_fraction_range")
    for mode in ("nested", "strict_only"):
        entry = arm["graph"]["refs"][mode]
        draws = entry["draws"]
        check.same(len(draws), 99, path + ".graph." + mode + ".draw_count")
        for j, draw in enumerate(draws):
            check.same("C_A" in draw, "C_A" in rebuilt,
                       path + ".graph." + mode + f".draw[{j}].A_support")
            if "C_A" in rebuilt and "C_A" in draw:
                check.same(draw["C_A"], rebuilt["C_A"],
                           path + ".graph." + mode + f".draw[{j}].A_invariant")
            check.same("C_W" in draw, "C_A" in draw,
                       path + ".graph." + mode + f".draw[{j}].W_support")
            for key in ("L", "K", "W"):
                has_d = "C_" + key in draw and "C_A" in draw
                check.same("D_" + key in draw, has_d,
                           path + ".graph." + mode + f".draw[{j}].D_{key}_support")
                if has_d:
                    check.same(draw["D_" + key], draw["C_" + key] - draw["C_A"],
                               path + ".graph." + mode + f".draw[{j}].D_{key}")
            for value in draw.values():
                check.truth(isinstance(value, (int, float)) and math.isfinite(value),
                            path + ".graph." + mode + f".draw[{j}].finite")
            check.null_draw_values += len(draw)
        for key in ("C_L", "C_K", "C_W"):
            s = stats(draw.get(key) for draw in draws)
            original = entry["summary"][key]
            contrast = rebuilt[key] - s["median"] if key in rebuilt and s["n"] >= 80 else None
            check.same(original, {"null": s, "contrast": contrast},
                       path + ".graph." + mode + ".summary." + key)


def verify_summary(result, check):
    windows = result["windows"]
    names = ["full", "thin50_r0", "thin25_r0", "thin50_r1", "thin25_r1",
             "thin50_r2", "thin25_r2", "vegetation", "matched_r0", "matched_r1", "matched_r2"]
    expected = {"windows": len(windows), "arms": {}}
    for name in names:
        arms = [w["arms"][name] for w in windows]
        scored = [a for a in arms if "graph" in a]
        raw = {mode: stats(a["occupied"][mode]["contrast"] for a in scored)
               for mode in ("layer", "both")}
        refs = {mode: {key: stats(a["graph"]["refs"][mode]["summary"][key]["contrast"]
                                  for a in scored)
                       for key in ("C_L", "C_K", "C_W")}
                for mode in ("nested", "strict_only")}
        joint, difference, ca_difference, missing = [], [], [], 0
        for window in windows:
            full = window["arms"]["full"]
            arm = window["arms"][name]
            x = full.get("occupied", {}).get("both", {}).get("contrast")
            y = arm.get("occupied", {}).get("both", {}).get("contrast")
            if x is not None:
                if y is None:
                    missing += 1
                else:
                    joint.append(window["index"])
                    difference.append(y - x)
            x = full.get("graph", {}).get("observed", {}).get("C_A")
            y = arm.get("graph", {}).get("observed", {}).get("C_A")
            if x is not None and y is not None:
                ca_difference.append(y - x)
        expected["arms"][name] = {
            "attempted": len(windows), "admitted": len(scored),
            "stopped": len(windows) - len(scored),
            "selected_returns": stats(a.get("selected_returns") for a in arms),
            "occupied": raw, "occupied_gate": gate(raw["both"]),
            "graph": {
                "n": len(scored),
                "observed": {key: stats(a["graph"]["observed"].get(key) for a in scored)
                             for key in KEYS},
                "refs": refs,
                "L_gate": gate(refs["nested"]["C_L"]) and gate(refs["strict_only"]["C_L"]),
            },
            "paired_with_full": {
                "occupied_both_change": stats(difference),
                "observed_C_A_change": stats(ca_difference),
                "joint_supported_windows": joint,
                "full_supported_missing": missing,
            },
        }
    expected["vegetation_minus_matched"] = {}
    for rep in range(3):
        joint, difference = [], []
        for window in windows:
            veg = window["arms"]["vegetation"].get("occupied", {}).get("both", {}).get("contrast")
            matched = window["arms"][f"matched_r{rep}"].get("occupied", {}).get("both", {}).get("contrast")
            if veg is not None and matched is not None:
                joint.append(window["index"])
                difference.append(veg - matched)
        expected["vegetation_minus_matched"][f"r{rep}"] = {
            "occupied_both": stats(difference), "joint_supported_windows": joint,
        }
    density_names = ["full"] + [name for name in names if name.startswith("thin")]
    expected["robust_thinning_raw_both"] = all(expected["arms"][name]["occupied_gate"]
                                              for name in density_names)
    expected["robust_thinning_graph_L"] = all(expected["arms"][name]["graph"]["L_gate"]
                                             for name in density_names)
    previous = check.n
    errors_before = len(check.errors)
    check.same(result["summary"], expected, result["site"] + ".summary")
    check.summary_values += check.n - previous
    return {"status": "passed" if len(check.errors) == errors_before else "failed",
            "checks": check.n - previous, "arms": len(names)}


def audit(result, masks):
    check = Checks()
    site = result["site"]
    check.truth(not result.get("stop"), site + ".site_not_stopped")
    check.truth(result.get("complete") is not False, site + ".not_partial_checkpoint")
    used_keys = set()
    windows = result.get("windows", [])
    check.same(len(windows), 12, site + ".window_count")
    for wi, window in enumerate(windows):
        path = site + f".window[{wi}]"
        check.same(window["index"], wi, path + ".index")
        if window.get("stop"):
            check.truth(all("graph" not in a and "occ_key" not in a for a in window.get("arms", {}).values()), path + ".stopped_no_scores")
            continue
        dom_key = window["dom_key"]
        check.truth(dom_key in masks, path + ".domain_present")
        if dom_key not in masks: continue
        dom = masks[dom_key]
        used_keys.add(dom_key)
        check.same(list(dom.shape), list(SHAPE), path + ".domain_shape")
        check.truth(dom.dtype == bool, path + ".domain_boolean")
        check.truth(np.all(dom == dom[:, :, :1]), path + ".domain_vertical_prism")
        candidates = window["candidates"]
        n_legacy = candidates["legacy"]
        n_vegetation = candidates["vegetation"]
        check.truth(n_legacy > 0, path + ".legacy_candidates_present")
        check.truth(0 <= n_vegetation <= n_legacy, path + ".vegetation_candidate_range")
        check.same(candidates["halo_area_m2"], 3136, path + ".halo_area_m2")
        check.same(sum(candidates["class_counts"].values()), n_legacy, path + ".class_count_total")
        check.same(sum(candidates["class_counts"].get(str(k), 0) for k in (3, 4, 5)),
                   n_vegetation, path + ".vegetation_class_count")
        check.truth(0 <= candidates["core_vegetation"] <= candidates["core_legacy"] <= n_legacy,
                    path + ".core_candidate_range")
        site_index = ("SERC", "SWALLOW").index(site)
        seeds = [20261214 + site_index * 10000000 + wi * 1009 + rep * 99991 for rep in range(3)]
        check.same(window["permutation_seeds"], seeds, path + ".permutation_seeds")
        permutations = [np.random.default_rng(seed).permutation(n_legacy) for seed in seeds]
        occ_by_arm = {}
        expected_names = ["full", "vegetation"] + [name for rep in range(3)
                         for name in (f"thin50_r{rep}", f"thin25_r{rep}", f"matched_r{rep}")]
        check.same(sorted(window["arms"]), sorted(expected_names), path + ".arm_names")
        for name, arm in window["arms"].items():
            sub = path + "." + name
            if name == "full": expected_selected = n_legacy
            elif name.startswith("thin50_"): expected_selected = n_legacy // 2
            elif name.startswith("thin25_"): expected_selected = n_legacy // 4
            elif name == "vegetation" or name.startswith("matched_"): expected_selected = n_vegetation
            else: expected_selected = None
            check.same(arm["selected_returns"], expected_selected, sub + ".selected_returns")
            if "candidate_fraction" in arm and n_legacy:
                check.same(arm["candidate_fraction"], expected_selected / n_legacy, sub + ".candidate_fraction")
            if (name == "vegetation" or name.startswith("matched_")) and n_vegetation == 0:
                check.truth(bool(arm.get("stop")), sub + ".absent_vegetation_not_scored")
            if arm.get("stop"):
                check.truth("occ_key" not in arm, sub + ".stopped_no_mask")
                continue
            if name == "full":
                chosen = np.arange(n_legacy, dtype=np.int64)
            elif name.startswith(("thin", "matched")):
                rep = int(name.rsplit("r", 1)[1])
                chosen = permutations[rep][:expected_selected]
            else:
                chosen = None
            if chosen is not None:
                expected_hash = hashlib.sha256(np.sort(chosen).astype("<i8").tobytes()).hexdigest()
                check.same(arm["selection_sha256"], expected_hash, sub + ".selection_index_hash")
            occ_key = arm["occ_key"]
            check.truth(occ_key in masks, sub + ".mask_present")
            if occ_key not in masks: continue
            occ = masks[occ_key]
            occ_by_arm[name] = occ
            used_keys.add(occ_key)
            check.same(list(occ.shape), list(SHAPE), sub + ".shape")
            check.truth(occ.dtype == bool, sub + ".boolean")
            check.truth(not (occ & ~dom).any(), sub + ".subset_domain")
            scores, profiles, aux, counts, component_profiles = observed(occ, dom)
            graph = arm["graph"]
            check.same(graph["observed"], scores, sub + ".observed")
            check.same(graph["profiles"], profiles, sub + ".profiles")
            check.same(graph["aux"], aux, sub + ".aux")
            check.same({key: arm["counts"][key] for key in counts}, counts, sub + ".counts")
            selected_core = arm["counts"]["selected_core_returns"]
            check.truth(counts["core_occupied"] <= selected_core <= arm["selected_returns"],
                        sub + ".selected_core_range")
            if name == "full":
                check.same(selected_core, candidates["core_legacy"], sub + ".full_core_count")
            elif name == "vegetation":
                check.same(selected_core, candidates["core_vegetation"], sub + ".vegetation_core_count")
            if "component_profiles" in graph:
                check.same(graph["component_profiles"], component_profiles,
                           sub + ".component_profiles")
            check.geometry_arms += 1
            check.observed_values += len(scores)
            verify_references(arm, scores, check, sub)
        if "full" in occ_by_arm:
            full = occ_by_arm["full"]
            for name, occ in occ_by_arm.items():
                check.truth(not (occ & ~full).any(), path + "." + name + ".subset_full")
        for rep in range(3):
            small, large = f"thin25_r{rep}", f"thin50_r{rep}"
            if small in occ_by_arm and large in occ_by_arm:
                check.truth(not (occ_by_arm[small] & ~occ_by_arm[large]).any(),
                            path + f".nested_thinning_r{rep}")
    check.same(sorted(masks.keys()), sorted(used_keys), site + ".no_unused_masks")
    summary = verify_summary(result, check)
    return {
        "schema": "V8-independent-mask-and-saved-draw-readback-v1",
        "site": site,
        "passed": not check.errors and summary.get("status") != "schema_pending",
        "checks": check.n,
        "windows": len(windows),
        "geometry_arms": check.geometry_arms,
        "observed_score_values": check.observed_values,
        "null_draw_values_read": check.null_draw_values,
        "summary_checks": check.summary_values,
        "maximum_absolute_numeric_error": check.max_error,
        "summary_verification": summary,
        "errors": check.errors,
        "scope": [
            "All saved occupancy masks independently traversed with six-neighbour BFS.",
            "A/L/K and volume-weighted all-component W rebuilt from saved masks.",
            "Saved graph null C_A invariance and D arithmetic checked for every draw.",
            "All saved null medians, support counts, contrasts and chain C_A summaries recomputed.",
            "Random candidate-index selection hashes replayed from frozen seeds and candidate counts.",
            "All site summaries, paired comparisons, support losses and frozen gates recomputed.",
        ],
        "limits": [
            "Starts from saved masks; source acquisition, ground normalization, canonical candidate coordinates and selected-index-to-voxel mapping are not independently replayed.",
            "Null mask generation and per-null geometry are not independently replayed; saved null scores are reaggregated.",
            "Masks identify return complement, not calibrated free or animal-accessible space.",
        ],
    }


def selftest():
    # Face connectivity excludes diagonal contacts.
    tiny = np.zeros((2, 2, 2), bool)
    tiny[0, 0, 0] = tiny[1, 1, 1] = True
    assert components(tiny)[1] == 2
    dom = np.ones(SHAPE, bool)
    empty = np.zeros(SHAPE, bool)
    scores, profiles, aux, counts, comp = observed(empty, dom)
    assert all(abs(x) < TOL for x in scores.values())
    assert counts["eligible0"] == counts["eligible2"] == 4000
    assert aux["0"]["ncomp"] == 1 and comp["0"] == [profiles["0"]["A"]]
    # A core barrier reconnects around its ends within the halo.
    barrier = empty.copy()
    barrier[14, 4:24, :] = True
    _, pp, aa, _, _ = observed(barrier, dom)
    assert sum(pp["0"]["L"]) == sum(pp["0"]["A"]) > sum(pp["0"]["K"])
    assert aa["0"]["ncomp"] == 1
    # A full horizontal obstruction splits components and decreases their weighted gap.
    horizontal = empty.copy()
    horizontal[:, :, 6] = True
    _, pp, aa, _, cc = observed(horizontal, dom)
    assert aa["0"]["ncomp"] == 2
    weighted = sum(sum(p) * gap(p) for p in cc["0"]) / sum(pp["0"]["A"])
    assert gap(pp["0"]["A"]) > weighted
    assert supported([20, 0, 0, 0]) is False
    assert supported([18, 1, 1, 0]) is True
    print("V8_INDEPENDENT_SELFTEST_PASS", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result", type=Path, nargs="?")
    parser.add_argument("masks", type=Path, nargs="?")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        if args.result is None: return
    if args.result is None or args.masks is None:
        parser.error("result and masks paths required")
    payload = args.result.read_bytes()
    data = json.loads(payload)
    with np.load(args.masks, allow_pickle=False) as archive:
        masks = {name: archive[name] for name in archive.files}
    answer = audit(data, masks)
    answer["input_receipts"] = {
        "json_sha256": hashlib.sha256(payload).hexdigest(),
        "mask_archive_sha256": hashlib.sha256(args.masks.read_bytes()).hexdigest(),
    }
    text = json.dumps(answer, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text)
    print(text)
    if not answer["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
