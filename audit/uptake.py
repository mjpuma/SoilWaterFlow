from ctypes import CDLL, c_void_p
import numpy as np
import os, subprocess, tempfile
from pathlib import Path
from unittest.mock import patch

src = Path("legacy/fortran")
with tempfile.TemporaryDirectory() as tmp:
    lib = Path(tmp) / "uptake.so"
    subprocess.run(
        [
            os.getenv("FC", "gfortran"),
            "-shared",
            "-fPIC",
            "-ffixed-line-length-none",
            "-std=legacy",
            str(src / "TRANSPIR.FOR"),
            str(src / "FNCKREL.FOR"),
            "-o",
            str(lib),
        ],
        check=True,
    )
    f = CDLL(str(lib)).transpir_
f.restype = None


def ft(h, s, dz, w, m, n, a, b, hw, tp):
    def pad(x):
        return np.pad(x, (0, 320 - len(x)))

    args = [
        0.0,
        1.0,
        0.0,
        1.0,
        pad(h),
        np.pi,
        800.0,
        tp,
        0.0,
        hw,
        a,
        b,
        1.0,
        pad(dz),
        pad(m),
        pad(w),
        np.int32(n),
        0.0,
        4.9,
        np.ones(320, np.int32),
        pad(s),
        np.zeros(320),
        0.0,
    ]
    keep = [np.asarray(x) for x in args]
    f(*(c_void_p(x.ctypes.data) for x in keep))
    return keep[-2][: len(h)], float(keep[-1])


from dataclasses import replace
from soilwaterflow.model import Soil, Variety, simulate

N_DAYS = 120  # one rainy season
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
        r[DRY_SPELL[0] : DRY_SPELL[1]] *= rng.uniform(0.0, 0.6)
        wet = rng.random(N_DAYS) < r
        out[i] = np.where(wet, rng.exponential(11.0, N_DAYS), 0.0)
    return out


def canopy(n_days):
    """Seasonal canopy cover: 0.2 at sowing to 1 by day 45, falling to 0.6 at harvest."""
    f = np.arange(n_days) / n_days
    return np.clip(
        np.minimum(0.2 + 0.8 * f / 0.375, 1.0 - 0.4 * np.clip((f - 0.8) / 0.2, 0, 1)),
        0,
        1,
    )


def main():
    soil = Soil.sandy_loam_example()
    maize = Variety.from_saturations(
        "maize",
        t_max=4.5,
        s_star=0.48,
        s_w=0.22,
        soil=soil,
        root_depth=700,
        root_shape=(1.0, 3.0),
    )
    sorghum = Variety.from_saturations(
        "sorghum",
        t_max=3.8,
        s_star=0.40,
        s_w=0.17,
        soil=soil,
        root_depth=1300,
        root_shape=(1.3, 1.7),
    )
    rain = seasons(N_SEASONS)
    kc = canopy(N_DAYS)
    kw = dict(depth=2000.0, dz=20.0, dt_max=0.05, s0=0.40, storm_hours=4.0)

    import soilwaterflow.model as model
    from soilwaterflow._kernel import _uptake_variety

    # Inspect actual inputs passed to run_column, then stop before integrating.
    class Stop(Exception):
        pass

    def capture(*a):
        dz, imatl = a[:2]
        rw, etm, nr, cs, cr, rt, hw, tp, ks = a[16:25]
        # Compare both crops at fixed bulk heads, including two stratified profiles.
        for top, deep in [(0.4, 0.4), (0.17, 0.6), (0.6, 0.17), (0.22, 0.22)]:
            s = np.where(np.arange(100) < 35, top, deep)
            h = np.array([soil.head(x) for x in s])
            out = np.zeros_like(rw)
            for v in (0, 1):
                t = _uptake_variety(
                    v,
                    0.5,
                    h,
                    s,
                    dz,
                    imatl,
                    a[8],
                    a[11],
                    ks,
                    rw,
                    etm,
                    nr,
                    cs,
                    cr,
                    rt,
                    hw,
                    tp,
                    out,
                )
                assert np.all(out[v, nr[v] :] == 0)
                if top == deep:
                    exact = 0.5 * min(
                        tp[v],
                        sum(dz[: nr[v]])
                        * max(h[0] - hw[v], 0)
                        / (cs[v] / (800 * top**12.8) + cr[v]),
                    )
                    assert abs(t - exact) < 0.00012
            print(
                "S above/below 700 mm",
                top,
                deep,
                "T by crop",
                out.sum(1),
                "shared layer total",
                out[:, :35].sum(),
            )
        rng = np.random.default_rng(4)
        for v in [0, 1]:
            worst = 0
            err = 0
            ef = 0
            for i in range(505):
                s = (
                    np.full(100, [0.17, 0.22, 0.4, 0.48, 0.6][i])
                    if i < 5
                    else rng.uniform(0.12, 0.85, 100)
                )
                h = np.array([soil.head(x) for x in s])
                out = np.zeros_like(rw)
                t = _uptake_variety(
                    v,
                    0.5,
                    h,
                    s,
                    dz,
                    imatl,
                    a[8],
                    a[11],
                    ks,
                    rw,
                    etm,
                    nr,
                    cs,
                    cr,
                    rt,
                    hw,
                    tp,
                    out,
                )
                fq, fs = ft(h, s, dz, rw[v], etm[v], nr[v], cs[v], cr[v], hw[v], tp[v])
                ef = max(ef, abs(fs * 0.5 - t), abs(fq * 0.5 - out[v]).max())
                g = (
                    0.5
                    * rw[v]
                    * etm[v]
                    * dz
                    / (cr[v] + cs[v] / (800 * np.maximum(s**12.8, 1e-11)))
                )
                lo, hi = hw[v], 0.0
                for _ in range(60):
                    mid = (lo + hi) / 2
                    q = g * np.maximum(h - mid, 0)
                    if q.sum() > tp[v] / 2:
                        lo = mid
                    else:
                        hi = mid
                if i < 5:
                    print(v, s[0], round(t * 2 / tp[v], 5))
                worst = max(worst, abs(q - out[v]).max())
                err = max(err, abs(q.sum() - t))
            print("max errors: layer, total (bisection), Fortran", worst, err, ef)
            assert ef < 1e-11 and max(worst, err) < 0.00012
        raise Stop

    with patch.object(model, "run_column", capture):
        try:
            simulate(soil, [maize, sorghum], rain[14], **kw)
        except Stop:
            pass

    for i in [14, 4, 22]:

        def run(vs, weights, dt=0.05):
            return simulate(
                soil,
                vs,
                rain[i],
                cover=kc[:, None] * weights,
                save_profiles=True,
                **dict(kw, dt_max=dt)
            )

        m, s = maize, sorghum
        a = run([m, s], [0.5, 0.5])
        b = run([s, m], [0.5, 0.5])
        c = run([m, m], [0.27, 0.73])
        d = run([m], [1])
        e = run([m, s], [0.5, 0.5], 0.005)
        print(
            i,
            a.transpiration.sum(0),
            a.transpiration_pot.sum(0),
            a.uptake_by_depth[:, :35].sum(1),
            a.uptake_by_depth[:, 35:].sum(1),
            "reverse,split,step",
            abs(a.transpiration - b.transpiration[:, ::-1]).max(),
            abs(c.transpiration.sum(1) - d.transpiration[:, 0]).max(),
            e.transpiration.sum(0) - a.transpiration.sum(0),
            flush=True,
        )
        assert abs(a.transpiration - b.transpiration[:, ::-1]).max() < 1e-9
        assert abs(c.transpiration.sum(1) - d.transpiration[:, 0]).max() < 1e-9
        assert abs(e.transpiration.sum(0) - a.transpiration.sum(0)).max() < 0.1
        for v in [
            s,
            replace(s, h_star=m.h_star, h_wilt=m.h_wilt),
            replace(s, frac=0.5),
        ]:
            for w in [v, replace(v, root_depth=m.root_depth, root_shape=m.root_shape)]:
                z = run([m if v.frac == 0.8 else replace(m, frac=0.5), w], [0.5, 0.5])
                print(
                    i,
                    w.h_wilt,
                    w.frac,
                    w.root_depth,
                    z.transpiration.sum(0),
                    z.transpiration.sum(),
                    z.stress.min(),
                    flush=True,
                )


if __name__ == "__main__":
    main()
