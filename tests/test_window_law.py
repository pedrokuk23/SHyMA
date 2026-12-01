"""pytest: closed-form law of the window dwell (Section 6.3, Fig. 4).

Recomputes one row of results/window_law.json from the released code (Concept B, 350 kg,
70 deg) and checks the law tau_q = H ln(q_hi/q_lo)/|hdot| against the simulated dwell.
"""
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, ROOT)


def test_window_law_row_and_accuracy():
    import run_window_law as wl
    r = wl.one(("B", 350.0, 70, None))
    ref = [x for x in json.load(open(os.path.join(ROOT, "results", "window_law.json")))["rows"]
           if x["concept"] == "B" and x["payload"] == 350.0 and x["el"] == 70][0]
    for name in ("threshold", "objective"):
        assert abs(r[name]["dwell"] - ref[name]["dwell"]) < 1e-9
        # where the q band opens and closes the window the law holds within 3 %
        if r[name]["bounds"] in (["q_lo", "q_hi"], ["q_hi", "q_lo"]):
            assert abs(r[name]["law"] - r[name]["dwell"]) / r[name]["dwell"] < 0.03
    assert r["threshold"]["bounds"] == ["q_lo", "q_hi"]
    q = r["qmid"]
    assert abs(q["H"] / q["a"] - 21.4) < 0.3
    assert abs(q["speed_term"]) < 0.05 * abs(q["density_term"])
