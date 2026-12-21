import json
from dataclasses import replace
import numpy as np
from soilwaterflow.model import Soil, Variety, simulate
N_DAYS = 120          # one rainy season
N_SEASONS = 40
DRY_SPELL = (40, 75)  # days with much less rain (around flowering)


def seasons(n, seed=4):
    """Daily rain for n seasons: Poisson storm arrivals with exponential depths, and a
    mid-season dry spell whose severity varies from season to season."""
    rng = np.random.default_rng(seed)
    rate = np.full(N_DAYS, 0.30)
    out = np.zeros((n, N_DAYS))
    for i in range(n):
        r = rate.copy()
        r[DRY_SPELL[0]:DRY_SPELL[1]] *= rng.uniform(0.0, 0.6)
        wet = rng.random(N_DAYS) < r
        out[i] = np.where(wet, rng.exponential(11.0, N_DAYS), 0.0)
    return out


def canopy(n_days):
    """Seasonal canopy cover: 0.2 at sowing to 1 by day 45, falling to 0.6 at harvest."""
    f = np.arange(n_days) / n_days
    return np.clip(np.minimum(0.2 + 0.8 * f / 0.375, 1.0 - 0.4 * np.clip((f - 0.8) / 0.2, 0, 1)), 0, 1)


def main():
    soil = Soil.sandy_loam_example()
    maize = Variety.from_saturations("maize", t_max=4.5, s_star=0.48, s_w=0.22, soil=soil,
                                     root_depth=700, root_shape=(1.0, 3.0))
    sorghum = Variety.from_saturations("sorghum", t_max=3.8, s_star=0.40, s_w=0.17, soil=soil,
                                       root_depth=1300, root_shape=(1.3, 1.7))
    sorghum_shallow = replace(sorghum, name="sorghum (maize roots)", root_depth=maize.root_depth,
                              root_shape=maize.root_shape)

    rain = seasons(N_SEASONS)
    kc = canopy(N_DAYS)
    kw = dict(depth=2000.0, dz=20.0, dt_max=0.05, s0=0.40, storm_hours=4.0)

    stands = {
        "maize alone": ([maize], np.c_[kc]),
        "sorghum alone": ([sorghum], np.c_[kc]),
        "mixture": ([maize, sorghum], np.c_[0.5 * kc, 0.5 * kc]),
        "mixture, sorghum with maize roots": ([maize, sorghum_shallow], np.c_[0.5 * kc, 0.5 * kc]),
    }

    samples = np.argsort(rain.sum(1))[[3,19,36]]
    out=[]
    for i in samples:
        runs=[]
        for vs,cov in stands.values():
            r=simulate(soil,vs,rain[i],cover=cov,save_profiles=True,**kw)
            print(i,r.rain.sum(),r.water_balance_error(),r.profiles['sat'].shape,r.z[:2],flush=True)
            assert abs(r.water_balance_error())<0.1
            runs.append(dict(t=r.transpiration.sum(1).round(4).tolist(),p=r.transpiration_pot.sum(1).round(4).tolist(),d=r.drainage.round(4).tolist(),s=np.rint(r.profiles['sat'].reshape(120,20,5).mean(2)*1000).astype(int).tolist()))
        out.append(dict(rain=rain[i].round(4).tolist(),runs=runs))
    open('runs.json','w').write(json.dumps(out,separators=(',',':')))
main()
