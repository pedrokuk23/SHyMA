"""Closed-form law of the test-window dwell and the velocity chart of the concepts.

In an exponential atmosphere rho ~ exp(-h/H), the dynamic pressure q = rho V^2 / 2 changes at the
logarithmic rate d ln q/dt = -hdot/H + 2 Vdot/V. In the test windows of the case study the speed term
is small, so a trajectory that crosses a dynamic-pressure band [q_lo, q_hi] stays in it for

    tau_q = H ln(q_hi / q_lo) / |hdot|,                                             (law)

independently of mass, booster and launch setting, which act only through the vertical speed |hdot|
and the Mach number M = V/a. A window [M_lo, M_hi] x [q_lo, q_hi] with dwell tau_min is therefore met
when, at the window, |hdot| <= H ln(q_hi/q_lo) / tau_min and V >= M_lo a: a band of the
(horizontal speed, vertical speed) plane in which every concept, mass and setting is one point.

This script sweeps concepts, test-vehicle masses and launch settings, compares the simulated dwell
with the law and records the velocity at the geometric middle of the objective q band
(sqrt(40 x 90) = 60 kPa) for the velocity chart (Fig. 5).

Output: results/window_law.json
"""
import json
import math
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import run_casestudy as cs  # noqa: E402
from shyma import analysis  # noqa: E402

ROOT = os.path.join(os.path.dirname(__file__), "..")
MASSES = (300.0, 350.0, 400.0, 450.0)
SETTINGS = {
    "A": [(e, None) for e in (55.0, 57.5, 60.0, 62.5, 65.0, 67.5, 70.0, 72.5, 75.0)],
    "B": [(e, None) for e in range(64, 88, 2)],
    "C": [(e, None) for e in range(64, 88, 2)],
    "D": [(e, c) for c in (24.0, 30.0) for e in range(66, 82, 2)],
}
Q_MID = math.sqrt(cs.OBJECTIVE["q_kpa"][0] * cs.OBJECTIVE["q_kpa"][1]) * 1e3   # Pa
NAMES = ("alt_lo", "alt_hi", "mach_lo", "mach_hi", "q_lo", "q_hi", "phase", "t_min")


def window_spec(concept, v, spec):
    t_min = None
    powered = concept == "D"
    if concept == "A":
        t_min = v.t_burnout + cs.DSEP
    if powered:
        t_min = [s for s in v.stages if s.name == "S30"][0].t_ign
    return analysis.TestWindow(phase=cs.PHASE[concept], t_min=t_min, powered=powered, **spec)


def bounds(W, tr, w):
    """Constraints that open and close the window (the smallest margin just outside it)."""
    ta, _, _ = tr.apogee()
    out = []
    for t_edge, side in ((w["t_start"], -1), (w["t_end"], 1)):
        k = min(range(len(tr.t)), key=lambda i: abs(tr.t[i] - t_edge)) + side
        k = max(0, min(len(tr.t) - 1, k))
        a, q, m = tr.alt[k] / 1e3, tr.q[k] / 1e3, tr.mach[k]
        g = [a - W.alt_km[0], W.alt_km[1] - a, 10 * (m - W.mach[0]), 10 * (W.mach[1] - m),
             0.1 * (q - W.q_kpa[0]), 0.1 * (W.q_kpa[1] - q),
             (ta - tr.t[k]) if W.phase == "ascent" else (tr.t[k] - ta),
             (tr.t[k] - W.t_min) if W.t_min is not None else 1e9]
        if tr.thrust[k] > 0 and not W.powered:
            out.append("thrust")
        else:
            out.append(NAMES[min(range(8), key=lambda i: g[i])])
    return out


def local(tr, k):
    """Vertical speed, horizontal speed, density scale height and speed of sound at sample k."""
    k = max(1, min(len(tr.t) - 2, k))
    dt = tr.t[k + 1] - tr.t[k - 1]
    hdot = (tr.alt[k + 1] - tr.alt[k - 1]) / dt
    H = -(tr.alt[k + 1] - tr.alt[k - 1]) / math.log(tr.rho[k + 1] / tr.rho[k - 1])
    vx = math.sqrt(max(tr.v[k] ** 2 - hdot ** 2, 0.0))
    return hdot, vx, H, tr.v[k] / tr.mach[k]


def law(tr, w, q_lo, q_hi):
    """Law evaluated with the vertical speed and scale height at the middle of the dwell."""
    k = min(range(len(tr.t)), key=lambda i: abs(tr.t[i] - 0.5 * (w["t_start"] + w["t_end"])))
    hdot, _, H, _ = local(tr, k)
    return H * math.log(q_hi / q_lo) / abs(hdot)


def at_qmid(concept, tr, W):
    """State where q crosses the middle of the objective band in the test phase (None if never)."""
    ta, _, ia = tr.apogee()
    rng = range(ia, len(tr.t) - 1) if W.phase == "descent" else range(ia - 1, 0, -1)
    for k in rng:   # descent: first crossing after apogee; ascent: last crossing before apogee
        if W.t_min is not None and tr.t[k] < W.t_min:
            continue
        if tr.thrust[k] > 0 and not W.powered:
            continue
        if (tr.q[k] - Q_MID) * (tr.q[k + 1] - Q_MID) <= 0:
            hdot, vx, H, a = local(tr, k)
            kk = max(1, min(len(tr.t) - 2, k))
            vdot = (tr.v[kk + 1] - tr.v[kk - 1]) / (tr.t[kk + 1] - tr.t[kk - 1])
            return {"t": tr.t[k], "alt_km": tr.alt[k] / 1e3, "mach": tr.mach[k], "hdot": hdot, "vx": vx,
                    "H": H, "a": a, "speed_term": 2.0 * vdot / tr.v[k], "density_term": -hdot / H}
    return None


def one(job):
    c, pl, el, coast = job
    kw = {"coast": coast} if coast is not None else {}
    v, tr = cs.fly(c, pl, el, **kw)
    r = {"concept": c, "payload": pl, "el": el, "coast": coast}
    # objective_q30: the objective window with its lower q bound relaxed to 30 kPa (requirement sensitivity)
    for name, spec in (("threshold", cs.WINDOW), ("objective", cs.OBJECTIVE),
                       ("objective_q30", dict(cs.OBJECTIVE, q_kpa=(30.0, cs.OBJECTIVE["q_kpa"][1])))):
        W = window_spec(c, v, spec)
        w = W.evaluate(tr)
        e = {"dwell": w["duration"], "met": w["met"]}
        if w["t_start"] is not None and w["duration"] > 0.2:
            e["bounds"] = bounds(W, tr, w)
            e["law"] = law(tr, w, spec["q_kpa"][0], spec["q_kpa"][1])
        r[name] = e
    r["qmid"] = at_qmid(c, tr, window_spec(c, v, cs.OBJECTIVE))
    return r


def stats(rows, name):
    """Error of the law where the q band opens and closes the window."""
    e = [(x[name]["law"] - x[name]["dwell"]) / x[name]["dwell"] for x in rows
         if x[name].get("bounds") in (["q_lo", "q_hi"], ["q_hi", "q_lo"])]
    if not e:
        return {"n": 0}
    return {"n": len(e), "mean": sum(e) / len(e), "rms": math.sqrt(sum(x * x for x in e) / len(e)),
            "max_abs": max(abs(x) for x in e)}


if __name__ == "__main__":
    t0 = time.time()
    jobs = [(c, m, el, co) for c, st in SETTINGS.items() for m in MASSES for el, co in st]
    with Pool(int(os.environ.get("MC_PROCS", "2"))) as p:
        rows = p.map(one, jobs)
    H = [x["qmid"]["H"] for x in rows if x["qmid"]]
    a = [x["qmid"]["a"] for x in rows if x["qmid"]]
    near = [x["qmid"] for x in rows if x["qmid"] and 20.0 <= x["qmid"]["alt_km"] <= 38.0]
    ha = sorted(q["H"] / q["a"] for q in near)
    res = {"rows": rows, "q_mid_kpa": Q_MID / 1e3, "H_over_a_median_s": ha[len(ha) // 2],
           "H_over_a_range_s": [ha[0], ha[-1]], "n_near": len(near),
           "H_qmid_km": [min(H) / 1e3, max(H) / 1e3], "a_qmid": [min(a), max(a)],
           "threshold_q_bound": stats(rows, "threshold"), "objective_q_bound": stats(rows, "objective"),
           "n_runs": len(rows)}
    from collections import Counter
    res["bounds_count"] = {n: dict(Counter("/".join(x[n]["bounds"]) for x in rows if x[n].get("bounds")))
                           for n in ("threshold", "objective")}
    # the chart as a classifier: met if, at q = 60 kPa, M >= M_lo and H/a ln(q_hi/q_lo)/(|hdot|/a) >= tau_min
    cls = {}
    for name, (qlo, qhi, mlo) in (("threshold", (20.0, 90.0, 6.0)), ("objective", (40.0, 90.0, 6.75)),
                                  ("objective_q30", (30.0, 90.0, 6.75))):
        ok = n = 0
        for x in rows:
            q = x["qmid"]
            if not q or not 20.0 <= q["alt_km"] <= 38.0:
                continue
            pred = q["mach"] >= mlo and q["H"] * math.log(qhi / qlo) / abs(q["hdot"]) >= cs.WINDOW["min_duration"]
            ok += pred == x[name]["met"]
            n += 1
        cls[name] = {"n": n, "correct": ok, "met": sum(x[name]["met"] for x in rows)}
    res["chart_classifier"] = cls
    res["cpu_s"] = time.time() - t0
    with open(os.path.join(ROOT, "results", "window_law.json"), "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1))
