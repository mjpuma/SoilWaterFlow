"""Single homogeneous layer at a fixed bulk head. Units mm and days."""

import numpy as np
from soilwaterflow.model import Soil

soil = Soil.sandy_loam_example()
potential = np.array([4.5, 3.8])
wilt = np.array([soil.head(s) for s in (0.22, 0.17)])
star = np.array([soil.head(s) for s in (0.48, 0.40)])
k = np.array([soil.conductivity(s) for s in (0.48, 0.40)])
# Resistances integrated over a uniform root zone. This deliberately
# removes geometry to isolate the effect of the two hydraulic pathways.
cs = k / (1 - k / soil.k_sat) * (star - 0.2 * wilt) / potential
cr = -0.8 * wilt / potential - cs / soil.k_sat


def solve(s, share, cover):
    h = soil.head(s)
    soil_r = cs / soil.conductivity(s)
    common = share * min(soil_r)
    local = cr + soil_r - common

    def demand(total):
        return cover * np.clip((h - common * total - wilt) / local, 0, potential)

    lo, hi = 0.0, cover @ potential
    for _ in range(80):
        mid = (lo + hi) / 2
        if demand(mid).sum() > mid:
            lo = mid
        else:
            hi = mid
    return demand(mid)


for s in [0.3, 0.35, 0.4, 0.45, 0.5]:
    for share in [0.0, 0.5, 1.0]:
        for c in np.eye(2):
            np.testing.assert_allclose(solve(s, share, c), solve(s, 0, c), atol=1e-12)
        print(s, share, solve(s, share, np.array([0.5, 0.5])))
