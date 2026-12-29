import sys
import numpy as np
sys.path.insert(0, "experiments")
import safsaf_score as s
from safsaf_reference import NX, NY, smooth


def test_shifted_copies_separate_shared_structure_from_none():
    rng = np.random.default_rng(3)
    f = lambda: smooth(rng.normal(size=(NY, NX)), 4)
    common, m = f(), f() > 0
    hit = s.against_shifts(common + f(), common + f(), m)
    miss = s.against_shifts(f(), f(), m)
    assert hit["r"] > hit["largest_shifted"] and 0.4 < hit["r"] < 0.6
    assert miss["r"] <= miss["largest_shifted"]
