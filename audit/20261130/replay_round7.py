"""Round 7 independent integer recurrence and selected binding checks.

Usage: python replay_round7.py /path/to/numerical-supplement
Needs actual finite-data/ and MANIFEST.json. Optional I3c witness records
are checked if present. No third-party packages; no network or writes.
Does NOT prove analytic action admissibility or redo multidimensional
integrals. Run the official reproduce-data and verify-finite-data separately.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("root", type=Path)
args = parser.parse_args()
root = args.root
manifest = json.loads((root / "MANIFEST.json").read_text(encoding="utf-8"))
files = {r["path"]: r for r in manifest["files"]}
assert len(files) == 727
selected = [p for p in files if p.startswith("finite-data/")]
assert len(selected) == 47
def checked(path):
    row = files[path]
    data = (root / path).read_bytes()
    assert len(data) == row["bytes"], path
    assert hashlib.sha256(data).hexdigest() == row["sha256"], path
    return data
for path in selected:
    checked(path)
print("PASS: 47 finite-data member hashes (internal manifest only)")
data = json.loads(checked("finite-data/finite-construction-data.json"))
assert data["schema"] == "finite-sieve-construction/2"
assert len(data["actions"]) == 106
Q = 2**80
actions = data["actions"]
assert sum(a["type"] == "one_step" for a in actions) == 70
assert sum(a["type"] == "two_step" for a in actions) == 36

for action in actions:
    s, s0, *phis = map(F, action["parameters"])
    assert 2 <= s <= 3 and s < s0 <= 5
    assert action["targets"] == [
        i for i in range(200) if 1 + F(i + 1, 50) <= s
    ]
    for field in ("h_weights", "H_weights", "point_terms"):
        assert all(0 <= int(j) < 200 and int(w) >= 0 for j, w in action[field])
    if action["type"] == "two_step":
        assert int(action["divisor"]) == 5
        p1, p2, p3 = phis
        a0, a1, a2, a3, b = (1 / x for x in (s0, p1, p2, p3, s))
        assert 2 < s < p3 < p2 < p1 < s0 <= 5
        assert a3 + 2*a1 < 1 and 3*a1 < 1 and a2 + 2*a1 < 1
        assert a0 < (1-a2)/2 < F(1, 3) < a2 < F(1, 2)
        assert s0*(1-b) > 2 and s0-1 <= 4 and s0*(2-2*a2) > 2
    else:
        assert action["type"] == "one_step" and int(action["divisor"]) == 1
        assert not phis
print("PASS: all 106 targets and 36 two-step rational parameter gates")

H = list(map(int, data["defect_initial"]["H"]))
h = list(map(int, data["defect_initial"]["h"]))
ell = list(map(int, data["buchstab_log_weight_lower_integers"]))
assert H == [Q*2327//100000 if i < 60 else 0 for i in range(200)]
assert h == [0]*200 and len(ell) == 200 and min(ell) >= 0
for r in range(1, 431):
    sh, sH = [0]*201, [0]*201
    for i in range(199, -1, -1):
        sh[i] = sh[i+1] + h[i]*ell[i]//Q
        sH[i] = sH[i+1] + H[i]*ell[i]//Q
    Hn, hn = H[:], h[:]
    for i in range(50, 200):
        Hn[i] = max(Hn[i], sh[max(50, i-49)])
        hn[i] = max(hn[i], sH[i-49])
    for action in actions:
        n = sum(H[int(j)]*int(w) for j, w in action["point_terms"])
        n += sum(h[int(j)]*int(w)//Q for j, w in action["h_weights"])
        n += sum(H[int(j)]*int(w)//Q for j, w in action["H_weights"])
        v = int(action["integer_base"]) + n//int(action["divisor"])
        for i in action["targets"]:
            Hn[i] = max(Hn[i], v)
    H, h = Hn, hn
    if str(r) in ("248", "312", "430"):
        t = data["defect_tables"][str(r)]
        dH = [a-b for a,b in zip(H, map(int,t["H"]))]
        dh = [a-b for a,b in zip(h, map(int,t["h"]))]
        assert len(dH) == len(dh) == 200
        assert min(dH+dh) >= 0
        if r == 430:
            assert all(d == 0 for d in dH+dh)
        print("ROUND", r, "min differences", min(dH), min(dh),
              "exact matches", sum(d == 0 for d in dH+dh), "of 400")
print("PASS: independent simultaneous recurrence")

def record(n):
    return json.loads(checked("finite-data/certificate-inputs/record-"+n+".json"))
ledger = record("0521")
assert data["upper_base_bounds"] == ledger["selected_upper_direct_base"]
assert [F(s["rational_lower"]) for s in data["upper_saving_bounds"]] == [
    F(s["value"]) for s in ledger["selected_upper_direct_savings"]
]
for i, v in enumerate((record("0761")["gain_lower"],
                       record("0532")["stored_gain_verified"],
                       record("0475")["gains"]["new_disjoint"])):
    assert F(v) == F(data["upper_saving_bounds"][i]["rational_lower"])
print("PASS: selected exact 22-term ledger, G1/G2/G3 field bindings")
if all((root / p).exists() for p in ("witnesses/record-0011.json",
                                    "witnesses/record-0588.json")):
    a = json.loads(checked("witnesses/record-0011.json"))
    b = json.loads(checked("witnesses/record-0588.json"))
    assert F(a["third_integral_upper_exact"]) == F(b["saved_upper_exact"]) == F(
        data["upper_base_bounds"]["compact_third"])
    gap = F(b["saved_upper_exact"]) - F(b["upper_exact"])
    assert gap > 0
    print("PASS: I3c saved record binding, exact slack", gap)
else:
    print("SKIP: I3c historical witness records absent")
print("PASS_LOCAL_ROUND7_REPLAY (retained integral inputs remain unproved here)")
