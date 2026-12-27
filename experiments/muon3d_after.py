"""The second muon finder on the four maps of test 23, whose answers were already open. A check, not a test.

    PYTHONPATH=. python experiments/muon3d_after.py

Needs data/muon/packet and data/muon/unsealed, which are not in the repository.
"""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from biondi import muon, muon3d
from experiments import muon_blind as blind

KEY = blind.ROOT / "data" / "muon" / "unsealed" / "answer_key_redacted.json"
LABEL = {"V": "hit", "H": "hit", "N": "neutral", "F": "false"}


def one(name):
    fact, key = blind.facts()[name], json.loads(KEY.read_text())["maps"][name]
    u, v, value, err = muon.read_map(blind.PACKET / fact["file"])
    label = {(a, b): c for a, b, c in key["labels"]}
    out = []
    for c in muon3d.find_voids(u, v, value, err, fact["quantity"], fact["nominal_overburden_m"]):
        i = int(np.argmin(np.hypot(u - c["u"], v - c["v"])))
        near = {}
        for void, o in key["objects"].items():
            if o["bins"]:
                b = np.array(o["bins"])
                a = b if b.ndim == 2 else np.c_[u[b], v[b]]
                d = float(np.hypot(*(a - (c["u"], c["v"])).T).min())
                if d <= 3:
                    near[void] = round(d, 1)
        out.append({k: c[k] for k in ("u", "v", "kind", "significance", "lead")}
                   | {"result": LABEL[label[(u[i], v[i])]], "within_3_deg": near})
    return name, out


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        result = dict(pool.map(one, "ABCD"))
    (blind.OUT / "muon3d_after.json").write_text(json.dumps(result, indent=1) + "\n")
    for name, found in result.items():
        for c in found:
            print(name, c)
