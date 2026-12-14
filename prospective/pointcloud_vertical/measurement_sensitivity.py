"""V8: fixed-domain return-count/class sensitivity; no animal-use inference."""
import hashlib
import json
import random
import numpy as np
from scipy import ndimage as ndi
from metrics import normalize
from real_cloud import profile
from clearance_niche import supported, mu
from halo_niche import make_masks, core_slice, matrix, inject, layer_draw, bits, unpack, trades, stats
from cleared_connectivity import eligible, evaluate_masks, randomize

RES = 2
SL = core_slice(8, RES)
CENTRES = [(x, y) for x in (-120, -40, 40, 120) for y in (-80, 0, 80)]
ARM_NAMES = ("full", "thin50_r0", "thin25_r0", "thin50_r1", "thin25_r1", "thin50_r2", "thin25_r2", "vegetation", "matched_r0", "matched_r1", "matched_r2")
GRAPH_KEYS = ("C_L", "C_K", "C_W")
OBS_KEYS = ("C_A", *GRAPH_KEYS)


def gate(s):
    return bool(s["n"] >= 10 and s["positive"] / s["n"] >= .75 and s["median"] > 0)


def sha_array(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def raw_ca(occ, dom):
    """Exact old C_A definition, without unused r4/components calculations."""
    comp = dom & ~occ
    dist = ndi.distance_transform_edt(np.pad(comp, 1, constant_values=False), sampling=RES)[1:-1, 1:-1, 1:-1]
    a = comp[SL].sum((0, 1))
    b = (comp & (dist > 2))[SL].sum((0, 1))
    if not (supported(a, RES) and supported(b, RES)):
        return None
    z = (np.arange(len(a)) + .5) * RES / 20
    return float(20 * ((mu(b, z, 2) - mu(b, z, -2)) - (mu(a, z, 2) - mu(a, z, -2))))


def occupied_refs(occ, dom, seed):
    observed = raw_ca(occ, dom)
    m, mask = matrix(occ, dom, SL)
    rng = np.random.default_rng(seed)
    draws = {"layer": [], "both": []}
    diagnostics = []
    for _ in range(99):
        a = layer_draw(m, rng)
        assert np.array_equal(a.sum(0), m.sum(0))
        draws["layer"].append(raw_ca(inject(occ, SL, mask, a), dom))
    for ch in range(3):
        rr = random.Random(seed + 98731 * (ch + 1))
        rows = bits(m)
        n = len(rows)
        changed = trades(rows, rr, 10 * n)
        h, chain = [], []
        for _ in range(33):
            changed += trades(rows, rr, n)
            a = unpack(rows, m.shape[1])
            assert np.array_equal(a.sum(0), m.sum(0)) and np.array_equal(a.sum(1), m.sum(1))
            h.append(float(np.mean(a != m)))
            chain.append(raw_ca(inject(occ, SL, mask, a), dom))
        draws["both"].extend(chain)
        diagnostics.append(dict(hamming=stats(h), trade_fraction=changed / (43 * n), C_A=stats(chain)))
    mix = bool(all(q["hamming"]["max"] > 0 for q in diagnostics) and np.median([q["hamming"]["median"] for q in diagnostics]) > 0)
    ans = dict(observed_C_A=observed, mix_basic=mix, chain_diagnostics=diagnostics)
    for mode, values in draws.items():
        s = stats(values)
        contrast = observed - s["median"] if observed is not None and s["n"] >= 80 and (mode != "both" or mix) else None
        ans[mode] = dict(draws=values, null=s, contrast=contrast)
    return ans


def graph_refs(occ, dom, seed):
    masks = eligible(occ, dom, RES)
    observed, aux, profiles = evaluate_masks(masks, SL, RES)
    refs = {}
    for i, mode in enumerate(("nested", "strict_only")):
        rng = np.random.default_rng(seed + i * 99991)
        draws = []
        for _ in range(99):
            a = randomize(masks, dom, SL, rng, mode)
            v, _, _ = evaluate_masks(a, SL, RES)
            if "C_A" in observed:
                assert abs(observed["C_A"] - v["C_A"]) < 1e-10
            draws.append(v)
        sums = {}
        for key in GRAPH_KEYS:
            s = stats(v.get(key) for v in draws)
            sums[key] = dict(null=s, contrast=observed[key] - s["median"] if key in observed and s["n"] >= 80 else None)
        refs[mode] = dict(draws=draws, summary=sums)
    counts = dict(core_occupied=int(occ[SL].sum()), core_domain=int(dom[SL].sum()),
                  eligible0=int(masks[0][SL].sum()), eligible2=int(masks[2][SL].sum()))
    return dict(observed=observed, aux=aux, profiles=profiles, refs=refs), counts


def prepare(a, global_ids, e, n, centre):
    """Normalize once; freeze full-data admission/domain before candidate selection."""
    out = dict(centre=list(centre))
    if len(a) < 100:
        out["stop"] = "low return count"
        return out, None, None
    xy, z = a[:, :2], a[:, 2]
    c, ret = a[:, 3].astype(int), a[:, 4].astype(int)
    start = np.array([e + centre[0] - 20, n + centre[1] - 20])
    u = xy - start
    halo = np.all((u >= -8) & (u < 48), axis=1)
    target = np.flatnonzero(halo)
    h = normalize(xy, z, c == 2, target)
    valid = np.isfinite(h) & (h >= -1)
    ids = target[valid]
    ux, vh, vc = u[ids], np.maximum(h[valid], 0), c[ids]
    core = np.all((ux >= 0) & (ux < 40), axis=1)
    raw_core = np.all((u[target] >= 0) & (u[target] < 40), axis=1)
    core_h = h[raw_core]
    col = np.floor(ux[core] / 2).astype(int)
    vg = np.isin(vc[core], [1, 3, 4, 5])
    p = profile(ux[core][vg], vh[core][vg])
    cov = len(np.unique(col, axis=0)) / 400
    high = len(np.unique(col[vg & (vh[core] > 5)], axis=0)) / 400
    audit = dict(core_coverage=cov, core_high_return_columns=high, H95=p["H95"] if p else None,
                 ground=int(((c == 2) & halo).sum()), core_ground_support=float(np.isfinite(core_h).mean()) if len(core_h) else 0,
                 classes={str(k): int((vc[core] == k).sum()) for k in np.unique(vc[core])})
    out["audit"] = audit
    if cov < .8 or high < .3 or p is None or p["H95"] < 10 or audit["ground"] < 20 or audit["core_ground_support"] < .8:
        out["stop"] = "forest proxy/core support"
        return out, None, None
    vxy = ux + 8
    m = np.zeros((28, 28), bool)
    columns = np.floor(vxy / 2).astype(int)
    m[tuple(columns.T)] = True
    outer = np.ones_like(m)
    outer[4:24, 4:24] = False
    ring = np.zeros_like(m)
    ring[[0, -1], :] = True
    ring[:, [0, -1]] = True
    upper = np.zeros_like(m)
    upper[tuple(columns[vh >= 22].T)] = True
    ha = dict(halo_columns=float(m[outer].mean()), ring_columns=float(m[ring].mean()),
              ground_support=float(np.isfinite(h).mean()) if len(h) else 0, valid=int(valid.sum()),
              columns_with_return_above22=float(upper[m].mean()) if m.any() else None,
              source_xy_encompasses=bool(np.all(start - 8 >= xy.min(0)) and np.all(start + 48 <= xy.max(0))))
    keep = np.isin(vc, [1, 3, 4, 5, 6])
    ha["upper_candidate_points"] = int(np.sum(keep & (vh >= 22) & (vh < 30)))
    out["halo_audit"] = ha
    if not (ha["source_xy_encompasses"] and ha["halo_columns"] >= .8 and ha["ring_columns"] >= .8 and ha["ground_support"] >= .8 and ha["valid"] >= 100):
        out["stop"] = "halo support"
        return out, None, None
    dom = np.repeat(m[:, :, None], 15, axis=2)
    keep &= vh < 30
    ci = ids[keep]
    cand = np.column_stack((xy[ci], vh[keep], c[ci], ret[ci], global_ids[ci]))
    order = np.lexsort(tuple(cand[:, j] for j in (5, 4, 3, 2, 1, 0)))
    cand = cand[order]
    idx = np.floor(np.column_stack((xy[ci] - start + 8, vh[keep])) / 2).astype(int)[order]
    assert np.all((idx >= 0) & (idx < np.array(dom.shape)))
    occ = np.zeros_like(dom)
    occ[tuple(idx.T)] = True
    assert not (occ & ~dom).any()
    legacy_occ, legacy_dom, legacy_audit = make_masks(xy, z, c, ret, start, 8, 2, False)
    assert legacy_occ is not None and np.array_equal(occ, legacy_occ) and np.array_equal(dom, legacy_dom)
    assert ha == legacy_audit
    veg = np.isin(cand[:, 3].astype(int), [3, 4, 5])
    inside = np.all((idx[:, :2] >= 4) & (idx[:, :2] < 24), axis=1)
    out["candidates"] = dict(legacy=len(cand), vegetation=int(veg.sum()), core_legacy=int(inside.sum()),
                             core_vegetation=int((inside & veg).sum()), halo_area_m2=3136,
                             class_counts={str(k): int((cand[:, 3] == k).sum()) for k in np.unique(cand[:, 3].astype(int))},
                             canonical_sha256=sha_array(cand))
    return out, dom, (idx, veg, inside)


def score_arm(idx, chosen, dom, seed, occ_key):
    occ = np.zeros_like(dom)
    occ[tuple(idx[chosen].T)] = True
    assert not (occ & ~dom).any()
    graph, counts = graph_refs(occ, dom, seed)
    occupied = occupied_refs(occ, dom, seed)
    if occupied["observed_C_A"] is not None:
        assert abs(occupied["observed_C_A"] - graph["observed"]["C_A"]) < 1e-10
    ans = dict(selected_returns=len(chosen), candidate_fraction=len(chosen) / len(idx) if len(idx) else None,
               selection_sha256=sha_array(np.sort(chosen).astype("<i8")), occ_key=occ_key,
               graph=graph, occupied=occupied, counts=counts)
    return ans, occ


def summarize(ws):
    ans = dict(windows=len(ws), arms={})
    for key in ARM_NAMES:
        scored = [w["arms"][key] for w in ws if "graph" in w["arms"][key]]
        occ = {mode: stats(a["occupied"][mode]["contrast"] for a in scored) for mode in ("layer", "both")}
        refs = {mode: {k: stats(a["graph"]["refs"][mode]["summary"][k]["contrast"] for a in scored) for k in GRAPH_KEYS} for mode in ("nested", "strict_only")}
        graph = dict(n=len(scored), observed={k: stats(a["graph"]["observed"].get(k) for a in scored) for k in OBS_KEYS},
                     refs=refs, L_gate=all(gate(q["C_L"]) for q in refs.values()))
        paired, obs_change, missing = [], [], 0
        for w in ws:
            full, arm = w["arms"]["full"], w["arms"][key]
            a = full.get("occupied", {}).get("both", {}).get("contrast")
            b = arm.get("occupied", {}).get("both", {}).get("contrast")
            if a is not None and b is not None:
                paired.append((w["index"], b - a))
            if a is not None and b is None:
                missing += 1
            a = full.get("graph", {}).get("observed", {}).get("C_A")
            b = arm.get("graph", {}).get("observed", {}).get("C_A")
            if a is not None and b is not None:
                obs_change.append(b - a)
        ans["arms"][key] = dict(attempted=len(ws), admitted=len(scored), stopped=len(ws) - len(scored),
                                selected_returns=stats(w["arms"][key].get("selected_returns") for w in ws),
                                occupied=occ, occupied_gate=gate(occ["both"]), graph=graph,
                                paired_with_full=dict(occupied_both_change=stats(v for _, v in paired), observed_C_A_change=stats(obs_change),
                                                      joint_supported_windows=[i for i, _ in paired], full_supported_missing=missing))
    ans["vegetation_minus_matched"] = {}
    for rep in range(3):
        pairs = []
        for w in ws:
            a = w["arms"]["vegetation"].get("occupied", {}).get("both", {}).get("contrast")
            b = w["arms"][f"matched_r{rep}"].get("occupied", {}).get("both", {}).get("contrast")
            if a is not None and b is not None:
                pairs.append((w["index"], a - b))
        ans["vegetation_minus_matched"][f"r{rep}"] = dict(occupied_both=stats(v for _, v in pairs), joint_supported_windows=[i for i, _ in pairs])
    thinning = ["full"] + [k for k in ARM_NAMES if k.startswith("thin")]
    ans["robust_thinning_raw_both"] = all(ans["arms"][k]["occupied_gate"] for k in thinning)
    ans["robust_thinning_graph_L"] = all(ans["arms"][k]["graph"]["L_gate"] for k in thinning)
    return ans


class Readback:
    def __init__(self):
        self.checks = 0
        self.max_abs_error = 0.

    def compare(self, actual, expected, path):
        if isinstance(expected, dict):
            assert isinstance(actual, dict), path
            for k, v in expected.items():
                assert k in actual, (path, k)
                self.compare(actual[k], v, path + "/" + str(k))
        elif isinstance(expected, list):
            assert len(actual) == len(expected), path
            for i, (a, b) in enumerate(zip(actual, expected)):
                self.compare(a, b, path + "/" + str(i))
        else:
            self.checks += 1
            if isinstance(expected, float):
                error = abs(actual - expected)
                assert np.isfinite(error) and error <= 1e-10, (path, actual, expected)
                self.max_abs_error = max(self.max_abs_error, error)
            else:
                assert actual == expected, (path, actual, expected)


def baseline_check(w, old, check):
    key = f"window/{w['index']}"
    check.compare(w["centre"], old["centre"], key + "/centre")
    check.compare(w.get("stop"), old.get("stop"), key + "/stop")
    if "audit" in old:
        check.compare(w["audit"], old["audit"], key + "/audit")
    if "graph" not in old.get("arms", {}).get("primary", {}):
        assert "graph" not in w["arms"]["full"], key
        return
    a, b = w["arms"]["full"], old["arms"]["primary"]
    check.compare(w["halo_audit"], b["audit"], key + "/halo")
    for field in ("observed", "aux", "profiles"):
        check.compare(a["graph"][field], b["graph"][field], key + "/" + field)
    for mode in ("nested", "strict_only"):
        check.compare(a["graph"]["refs"][mode]["summary"], b["graph"]["refs"][mode], key + "/graph/" + mode)
    for mode in ("layer", "both"):
        check.compare(a["occupied"][mode], b["occupied_reference"][mode], key + "/raw/" + mode)
    for field in ("mix_basic", "chain_diagnostics"):
        check.compare(a["occupied"][field], b[field], key + "/" + field)


def run_site(v, e, n, site, old, checkpoint=None):
    """Return (JSON-ready result, bool masks for np.savez_compressed)."""
    assert site in ("SERC", "SWALLOW") and old["site"] == site
    assert len(old["windows"]) == len(CENTRES)
    si = ("SERC", "SWALLOW").index(site)
    ws, masks, check = [], {}, Readback()
    for i, centre in enumerate(CENTRES):
        ids = np.flatnonzero((abs(v[:, 0] - e - centre[0]) <= 43) & (abs(v[:, 1] - n - centre[1]) <= 43))
        w, dom, pool = prepare(v[ids], ids, e, n, centre)
        w.update(index=i, arms={})
        ws.append(w)
        if dom is None:
            w["arms"] = {k: dict(stop=w["stop"]) for k in ARM_NAMES}
            baseline_check(w, old["windows"][i], check)
            if checkpoint is not None:
                checkpoint(dict(site=site, windows=ws, summary=summarize(ws), complete=False), masks)
            continue
        dom_key = f"{site}_w{i:02d}_dom"
        w["dom_key"] = dom_key
        masks[dom_key] = dom
        idx, veg, inside = pool
        total, nveg = len(idx), int(veg.sum())
        selections = {"full": np.arange(total, dtype=np.int64), "vegetation": np.flatnonzero(veg)}
        w["permutation_seeds"] = []
        for rep in range(3):
            seed = 20261214 + si * 10000000 + i * 1009 + rep * 99991
            w["permutation_seeds"].append(seed)
            order = np.random.default_rng(seed).permutation(total)
            selections[f"thin50_r{rep}"] = order[:total // 2]
            selections[f"thin25_r{rep}"] = order[:total // 4]
            selections[f"matched_r{rep}"] = order[:nveg]
        for key in ARM_NAMES:
            chosen = selections[key]
            if (key == "vegetation" or key.startswith("matched")) and nveg == 0:
                w["arms"][key] = dict(stop="no classified vegetation returns; absence of labels is not empty habitat", selected_returns=0, candidate_fraction=0.)
                continue
            occ_key = f"{site}_w{i:02d}_{key}_occ"
            ent, occ = score_arm(idx, chosen, dom, 20261213 + 1009 * i, occ_key)
            ent["counts"]["selected_core_returns"] = int(inside[chosen].sum())
            w["arms"][key], masks[occ_key] = ent, occ
            if key == "full":
                baseline_check(w, old["windows"][i], check)
            print("V8_ARM " + json.dumps(dict(site=site, window=i, arm=key, selected=len(chosen), raw_both=ent["occupied"]["both"]["contrast"], graph_L={m:ent["graph"]["refs"][m]["summary"]["C_L"]["contrast"] for m in ("nested","strict_only")}), allow_nan=False), flush=True)
        for rep in range(3):
            small = masks[w["arms"][f"thin25_r{rep}"]["occ_key"]]
            large = masks[w["arms"][f"thin50_r{rep}"]["occ_key"]]
            full = masks[w["arms"]["full"]["occ_key"]]
            assert not (small & ~large).any() and not (large & ~full).any()
        if checkpoint is not None:
            checkpoint(dict(site=site, windows=ws, summary=summarize(ws), complete=False), masks)
    sums = summarize(ws)
    full = sums["arms"]["full"]
    replay = dict(windows=len(ws), primary_admitted=full["admitted"], occupied=full["occupied"], occupied_gate=full["occupied_gate"], graph={"primary": full["graph"]})
    old_primary = {k:old["summary"][k] for k in ("windows", "primary_admitted", "occupied", "occupied_gate")}
    old_primary["graph"] = {"primary": old["summary"]["graph"]["primary"]}
    check.compare(replay, old_primary, "summary")
    return dict(site=site, windows=ws, summary=sums, complete=True, baseline_readback=dict(checks=check.checks, max_abs_error=check.max_abs_error, passed=True, scope="fixed full masks against legacy make_masks; primary observations, profiles, null summaries, mixing and summary against preserved V6 artifact")), masks


def synthetic_tests():
    """No real point clouds: verify optimization, normalization/mask identity and ranks."""
    from halo_niche import reference, calc
    rng = np.random.default_rng(41214)
    checks, maximum = 0, 0.
    for density in (0., .08, .3):
        dom = np.ones((28, 28, 15), bool)
        occ = rng.random(dom.shape) < density
        new = occupied_refs(occ, dom, 20261213)
        old, diagnostics, mix = reference(occ, dom, 8, 20261213)
        check = Readback()
        check.compare(new["observed_C_A"], calc(occ, dom, 2, 8)["scores"].get("C_A"), "synthetic_observed")
        for mode in ("layer", "both"):
            check.compare(new[mode]["draws"], [x.get("C_A") for x in old[mode]], "synthetic_draws/" + mode)
        check.compare(new["chain_diagnostics"], diagnostics, "synthetic_chains")
        check.compare(new["mix_basic"], mix, "synthetic_mix")
        checks += check.checks
        maximum = max(maximum, check.max_abs_error)
    from neon_external import graph_refs as original_graph_refs
    occ = rng.random(dom.shape) < .08
    actual, _ = graph_refs(occ, dom, 20261213)
    expected = original_graph_refs(occ, dom, RES, 20261213, 99)
    graph_check = Readback()
    for key in ("observed", "aux", "profiles"):
        graph_check.compare(actual[key], expected[key], "synthetic_graph/" + key)
    for mode in ("nested", "strict_only"):
        graph_check.compare(actual["refs"][mode]["summary"], expected["refs"][mode], "synthetic_graph/" + mode)
    checks += graph_check.checks
    maximum = max(maximum, graph_check.max_abs_error)
    gx, gy = np.meshgrid(np.arange(-42, 43, 2), np.arange(-42, 43, 2))
    ground = np.column_stack((gx.ravel(), gy.ravel(), np.zeros(gx.size), np.full(gx.size, 2), np.ones(gx.size)))
    cx, cy, ch = np.meshgrid(np.arange(-27, 28, 2), np.arange(-27, 28, 2), (8., 15., 24.), indexing="ij")
    canopy = np.column_stack((cx.ravel(), cy.ravel(), ch.ravel(), np.resize([1, 3, 5, 6], cx.size), np.resize([1, 2], cx.size)))
    a = np.vstack((ground, canopy, [[1, 1, -.5, 1, 1], [1, 1, -2, 1, 1], [1, 1, 30, 1, 1]]))
    w, dom, pool = prepare(a, np.arange(len(a)), 0, 0, (0, 0))
    assert dom is not None and "stop" not in w
    idx, veg, inside = pool
    assert len(idx) == len(canopy) + 1 and int(veg.sum()) == int(np.isin(canopy[:, 3], [3, 4, 5]).sum())
    perm = np.random.default_rng(20261214).permutation(len(idx))
    assert set(perm[:len(idx)//4]) <= set(perm[:len(idx)//2])
    return dict(passed=True, optimized_reference_checks=checks, maximum_absolute_error=maximum, synthetic_candidates=len(idx))


def tests():
    result = synthetic_tests()
    print("V8_SYNTHETIC " + json.dumps(result, allow_nan=False), flush=True)
    return result
