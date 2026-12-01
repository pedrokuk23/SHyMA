"""Light mission: the objective window (Mach 7) with a lighter test vehicle.

With 400 kg no setting meets the objective window (results/optimizer.json, max_dwell_400 and
objective_350). This script analyses the lightest-vehicle missions that do meet it:
re-entry tests B and C with 350 kg at the elevations that maximize the objective dwell
(optimizer.json, objective_350) and the delayed-ignition test D with 300 kg at the grid point
of results/casestudy.json with the longest objective dwell. For each one it reports the
nominal trajectory (threshold and objective dwell, window conditions, tracking and link from
CLA and CLBI, heating, impact) and a Monte Carlo with the dispersions, the residual-dispersion
amplitude and the common random numbers of the base set of run_montecarlo.py.

Output: results/light_mission.json
"""
import json
import os
import random
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import run_casestudy as cs  # noqa: E402
import run_montecarlo as mc  # noqa: E402
from shyma import dispersion as D  # noqa: E402

ROOT = os.path.join(os.path.dirname(__file__), "..")
N = int(os.environ.get("LM_N", "1000"))


def missions():
    op = json.load(open(os.path.join(ROOT, "results", "optimizer.json")))
    gD = json.load(open(os.path.join(ROOT, "results", "casestudy.json")))["grid"]["D"]
    out = {}
    for c in "BC":
        o = op["objective_350"][c]
        out[c] = {"concept": c, "payload": 350.0, "el": o["x"]["el"], "coast": None}
    best = None
    for i, row in enumerate(gD["300"]):
        for j, x in enumerate(row):
            if x["objective_met"] and (best is None or x["objective_s"] > best[0]):
                best = (x["objective_s"], gD["elevations"][j], gD["coasts"][i])
    out["D"] = {"concept": "D", "payload": 300.0, "el": best[1], "coast": best[2]}
    # reference: the nominal 400 kg missions, which meet the threshold but not the objective window
    out["B400"] = {"concept": "B", "payload": 400.0, "el": cs.NOMINAL["B"], "coast": None}
    out["D400"] = {"concept": "D", "payload": 400.0, "el": cs.NOMINAL["D"], "coast": cs.COAST_D}
    return out


def nominal(m):
    kw = {"coast": m["coast"]} if m["coast"] is not None else {}
    v, tr = cs.fly(m["concept"], m["payload"], m["el"], **kw)
    s = cs.summarize(m["concept"], v, tr, full=True)
    w, wo, _, _ = cs.windows(m["concept"], v, tr)
    keep = ("window_s", "objective_s", "steady_s", "apogee_km", "impact_range_km", "mach_max",
            "q_max_ascent_kpa", "qalpha_max_kpa_deg", "window_alt_km", "window_mach", "window_q_kpa",
            "window_q_mean_kpa", "window_downrange_km", "window_stations", "T_le_window_K",
            "qdot_le_window_MW", "burnout_mach")
    out = {k: s.get(k) for k in keep}
    ks_w = [k for k, t in enumerate(tr.t) if w["t_start"] is not None and w["t_start"] <= t <= w["t_end"]]
    out["window_mach_max"] = max(tr.mach[k] for k in ks_w) if ks_w else None
    # objective-window conditions
    out["objective_alt_km"] = out["objective_mach"] = out["objective_q_kpa"] = None
    out["objective_downrange_km"] = out["objective_cla_el_deg"] = None
    if wo["t_start"] is not None:
        ks = [k for k, t in enumerate(tr.t) if wo["t_start"] <= t <= wo["t_end"]]
        out["objective_alt_km"] = [tr.alt[ks[0]] / 1e3, tr.alt[ks[-1]] / 1e3]
        out["objective_mach"] = [tr.mach[ks[0]], tr.mach[ks[-1]]]
        out["objective_q_kpa"] = [tr.q[ks[0]] / 1e3, tr.q[ks[-1]] / 1e3]
        from shyma import earth
        out["objective_downrange_km"] = [earth.great_circle_km(cs.SITE[0], cs.SITE[1], tr.lat[ks[0]], tr.lon[ks[0]]),
                                         earth.great_circle_km(cs.SITE[0], cs.SITE[1], tr.lat[ks[-1]], tr.lon[ks[-1]])]
        els = []
        for k in ks:
            x, y, z = earth.llh_to_ecef(tr.lat[k], tr.lon[k], tr.alt[k])
            el, _, _ = earth.look_angles((cs.SITE[0], cs.SITE[1], 0.0), x, y, z)
            els.append(el)
        out["objective_cla_el_deg"] = [min(els), max(els)]
    for st in ("CLA", "CLBI"):
        out["tau_use_threshold_" + st] = cs.useful_window(tr, w, station=st, ant_loss_db=mc.ANT_LOSS_DB,
                                                          fade_db=mc.FADE_DB, mask_deg=mc.ELEV_MASK_DEG)
        out["tau_use_objective_" + st] = cs.useful_window(tr, wo, station=st, ant_loss_db=mc.ANT_LOSS_DB,
                                                          fade_db=mc.FADE_DB, mask_deg=mc.ELEV_MASK_DEG)
    out["tau_objective_onboard"] = cs.useful_window(tr, wo, need_link=False)
    return out


_M = None


def one(args):
    m, d = args
    kw = {"coast": m["coast"] + d["dcoast"]} if m["coast"] is not None else {}
    c = m["concept"]
    v, tr = cs.fly(c, m["payload"] * d["pl"], m["el"] + d["del"], az=cs.AZIMUTH + d["daz"], rho_factor=d["rho"],
                   dt=0.02, rec=5, wind=D.wind_of(d), dT=D.temp_of(d), beta_tv=cs.BETA_TV * d["beta"],
                   beta_stack=cs.BETA_TV, cd_scale=d["cd"], impulse_factor=(d["imp1"], d["imp2"]),
                   dry_factor=d["dry"], burn_factor=(d["burn1"], d["burn2"]), **kw)
    dsep = max(cs.DSEP + d["dsep"], 0.0)
    s = cs.summarize(c, v, tr, dsep=dsep, light=True)
    w, wo, _, _ = cs.windows(c, v, tr, dsep)
    return {"window_s": s["window_s"], "window_met": s["window_met"], "objective_s": s["objective_s"],
            "objective_met": s["objective_met"], "impact_range_km": s["impact_range_km"],
            "impact_lat": s["impact_lat"], "impact_lon": s["impact_lon"],
            "tau_use_cla": cs.useful_window(tr, w, ant_loss_db=mc.ANT_LOSS_DB, fade_db=mc.FADE_DB,
                                            mask_deg=mc.ELEV_MASK_DEG),
            "tau_obj_cla": cs.useful_window(tr, wo, ant_loss_db=mc.ANT_LOSS_DB, fade_db=mc.FADE_DB,
                                            mask_deg=mc.ELEV_MASK_DEG)}


def dispersed(m, k_wind):
    rng = random.Random(mc.SEED)        # common random numbers with the base set
    draws = [D.sample(rng, k_wind, 1.0) for _ in range(N)]
    with Pool(int(os.environ.get("MC_PROCS", "2"))) as p:
        out = p.map(one, [(m, d) for d in draws])
    n = len(out)
    k_thr = sum(o["window_met"] for o in out)
    k_obj = sum(o["objective_met"] for o in out)
    k_use = sum(o["tau_use_cla"] >= 3.0 for o in out)
    k_obj_cla = sum(o["tau_obj_cla"] >= 3.0 for o in out)
    lats = [o["impact_lat"] for o in out]
    lons = [o["impact_lon"] for o in out]
    e = D.ellipse(sum(lats) / n, sum(lons) / n, lats, lons)
    obj = [o["objective_s"] for o in out]
    return {"n": n,
            "p_window": k_thr / n, "p_window_ci95": D.clopper_pearson(k_thr, n),
            "p_objective": k_obj / n, "p_objective_ci95": D.clopper_pearson(k_obj, n),
            "p_use_cla": k_use / n, "p_use_cla_ci95": D.clopper_pearson(k_use, n),
            "p_objective_use_cla": k_obj_cla / n,
            "objective_p05": D.percentile(obj, 0.05), "objective_p50": D.percentile(obj, 0.5),
            "objective_p95": D.percentile(obj, 0.95),
            "range_mean": sum(o["impact_range_km"] for o in out) / n,
            "ellipse": {k: v for k, v in e.items() if k not in ("x_km", "y_km")}}


if __name__ == "__main__":
    t0 = time.time()
    k = mc.k_wind_calibrated()
    res = {"N": N, "seed": mc.SEED, "k_wind": k, "missions": {}}
    for c, m in missions().items():
        r = {"setting": m, "nominal": nominal(m)}
        r["montecarlo"] = dispersed(m, k)
        res["missions"][c] = r
        print(c, m, {kk: r["nominal"][kk] for kk in ("window_s", "objective_s", "impact_range_km", "window_mach_max")},
              {kk: r["montecarlo"][kk] for kk in ("p_window", "p_objective", "p_use_cla", "objective_p05", "objective_p50")},
              flush=True)
    res["cpu_s"] = time.time() - t0
    with open(os.path.join(ROOT, "results", "light_mission.json"), "w") as f:
        json.dump(res, f, indent=1)
    print("done", round(res["cpu_s"]), "s")
