#!/usr/bin/env python3
"""Growth arm: simulated vs predicted kappa for SAMPLE singletons.

    python3 kappa_growth.py DIR --arm loud [--fractions 0.007,0.07] [--boot 2000]

Per replicate (cached in kg_<arm>_cache/, finished replicates are skipped):
  * subsample individuals of the final generation at each fraction f
  * for every selected variant: population count n, age t, beta, sample count k
  * observed  : sum beta^2 over sample singletons (k == 1)      (/ birth mean -> kappa)
  * predicted : sum over those singletons of the exact w(t, n) under the simulated
                demography (per-variant prediction; tests w itself)
Per arm:
  * analytic kappa from demography + f alone (what we would quote for UKB)

Two lambdas are reported:
  lam_nom = sigma2_m / V_S             (as typed into the config)
  lam_eff = sigma2_m / (V_S + V_P)     (selection actually felt by a carrier, V_P = V_G + V_E;
                                        V_G estimated from the tree as sum beta^2 2p(1-p))
"""
import argparse, csv, glob, os, zlib
import numpy as np
from scipy.special import logsumexp

_y, _w = np.polynomial.hermite_e.hermegauss(120)
QW, QX = _w / _w.sum(), _y**2                                  # x ~ chi2_1 nodes


# ----------------------------------------------------------------- theory (exact, no first order)
class Lineage:
    """log survival and log mean size (given survival) for lineages of age t = 0..T,
    on the quadrature nodes s = lam*x/2.  Kendall/linear-fractional law, sigma2_off = 1."""
    def __init__(self, N, lam, T):
        N = np.concatenate([N, np.full(max(0, T + 2 - len(N)), N[-1])])[:T + 2]
        self.N = N
        C = np.concatenate([[0.], np.cumsum(np.log(N[:T + 1] / N[1:T + 2]))])   # C[u], u=0..T+1
        s = (lam * QX / 2)[:, None]
        u = np.arange(1, T + 1)[None, :]
        logR = np.logaddexp.accumulate(C[1:T + 1][None, :] - s * u, axis=1)
        logR = np.concatenate([np.full((len(QX), 1), -np.inf), logR], 1)       # t = 0 .. T
        t = np.arange(T + 1)[None, :]
        self.lognbar = np.logaddexp(0, np.log(.5) + logR)                    # [nodes, t]
        self.logS = C[None, :T + 1] - s * t - self.lognbar

    def w(self, t, n):
        """exact E[beta^2 | t, n] / sigma2_m for arrays of ages and population counts"""
        ln = self.lognbar[:, t]
        with np.errstate(divide="ignore", invalid="ignore"):
            tail = np.where((n == 1)[None, :], 0.0, (n - 1)[None, :] * np.log1p(-np.exp(-ln)))
        lp = np.log(QW)[:, None] + self.logS[:, t] - ln + tail          # geometric P(n | t, alive)
        lp = np.where(np.isfinite(lp), lp, -np.inf)
        with np.errstate(invalid="ignore"):                 # impossible (t, n) -> nan, skipped
            return np.exp(logsumexp(lp + np.log(QX)[:, None], 0) - logsumexp(lp, 0))

    def kappa(self, f):
        """analytic kappa for sample singletons at sampling fraction f (geometric x Poisson)"""
        lf = np.log(f) + self.lognbar
        l1 = np.logaddexp(0, lf)
        lp = np.log(self.N[:self.logS.shape[1]])[None, :] + self.logS - l1 + (lf - l1)
        lw = np.log(QW) + logsumexp(lp, 1)
        return float(np.exp(logsumexp(lw + np.log(QX)) - logsumexp(lw)))


# ----------------------------------------------------------------- simulation side
def read_kv(path):
    with open(path, newline="") as f:
        return next(csv.DictReader(f, delimiter="\t"))


def read_demog(path):
    d = np.loadtxt(path, skiprows=1)
    return d[np.argsort(d[:, 0]), 1]                          # N[tau], tau = 0, 1, ...


def extract(trees, end_tick, fractions, rng):
    import tskit
    ts = tskit.load(trees)
    samp = ts.samples()
    ind = ts.tables.nodes.individual[samp]
    uind = np.unique(ind)
    subs = []
    for f in fractions:
        pick = rng.choice(uind, max(1, int(round(f * len(uind)))), replace=False)
        subs.append(samp[np.isin(ind, pick)])
    n_all, t_all, b_all, k_all = [], [], [], [[] for _ in fractions]
    for fi, sub in enumerate(subs):
        for tree in ts.trees(tracked_samples=sub):
            for site in tree.sites():
                if len(site.mutations) != 1:
                    continue
                m = site.mutations[0]
                ml = m.metadata.get("mutation_list") if isinstance(m.metadata, dict) else None
                if not ml or len(ml) != 1:
                    continue
                n = tree.num_samples(m.node)
                if n == 0 or n == len(samp):
                    continue
                k_all[fi].append(tree.num_tracked_samples(m.node))
                if fi == 0:
                    n_all.append(n); t_all.append(end_tick - int(ml[0]["slim_time"]))
                    b_all.append(float(ml[0]["selection_coeff"]))
    return (np.array(n_all), np.array(t_all), np.array(b_all),
            [np.array(k) for k in k_all], len(samp))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("directory", nargs="?")
    p.add_argument("--arm", required=True)
    p.add_argument("--fractions", default="0.007,0.07")
    p.add_argument("--boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--redo", action="store_true")
    a = p.parse_args()
    F = [float(x) for x in a.fractions.split(",")]
    cache = f"kg_{a.arm}_cache"
    os.makedirs(cache, exist_ok=True)

    # ---- per replicate: extract (skip cached) ---------------------------------------
    if a.directory:
        for tr in sorted(glob.glob(os.path.join(a.directory, f"{a.arm}_rep*.trees"))):
            stem, name = tr[:-6], os.path.basename(tr)[:-6]
            cf = os.path.join(cache, name + ".npz")
            if os.path.isfile(cf) and not a.redo:
                continue
            if not all(os.path.isfile(stem + x) for x in (".birth.tsv", ".meta.tsv", ".demog.tsv")):
                continue
            meta, birth = read_kv(stem + ".meta.tsv"), read_kv(stem + ".birth.tsv")
            try:
                n, t, b, ks, n2 = extract(tr, int(float(meta["end_tick"])), F,
                                          np.random.default_rng(a.seed + zlib.crc32(name.encode())))
            except Exception as e:
                print(name, "skipped:", e, flush=True); continue
            N = read_demog(stem + ".demog.tsv")
            s2m = float(meta["mean_effect"])**2 + float(meta["sd_effect"])**2
            neutral = meta["neutral"] in ("T", "TRUE", "True") or float(meta["neutral"]) == 1
            p_ = n / n2
            vg = float((b**2 * 2 * p_ * (1 - p_)).sum())
            vp = vg + float(meta["V_E"])
            lams = [0., 0.] if neutral else [s2m / float(meta["V_S"]), s2m / (float(meta["V_S"]) + vp)]
            T = int(t.max())
            rows = []
            for k in ks:
                sel = k == 1
                row = [sel.sum(), (b[sel]**2).sum()]
                for lam in lams:                                   # [sum w, n with a finite w]
                    wv = Lineage(N, lam, T).w(t[sel], n[sel]) if lam > 0 else np.ones(sel.sum())
                    row += [np.nansum(wv), np.isfinite(wv).sum()]
                rows.append(row)
            np.savez(cf, rows=np.array(rows), birth=[float(birth["n_birth"]), float(birth["sum_beta2"])],
                     lams=lams, vg=vg, vp=vp, N=N)
            print(f"{name}: V_G~{vg:.3f}  lam_nom={lams[0]:.4g} lam_eff={lams[1]:.4g}  "
                  f"singletons per f: {[int(r[0]) for r in rows]}", flush=True)

    # ---- pool + bootstrap over replicates -------------------------------------------
    files = sorted(glob.glob(os.path.join(cache, "*.npz")))
    if not files:
        p.error("nothing extracted yet")
    D = [np.load(f) for f in files]
    R = np.stack([d["rows"] for d in D])     # reps x fractions x [n, Sb2, Sw_nom, nw_nom, Sw_eff, nw_eff]
    B = np.stack([d["birth"] for d in D])
    lams = D[0]["lams"]; N = D[0]["N"]
    vg = np.mean([float(d["vg"]) for d in D])

    def kap(R, B):
        base = B[..., 1] / B[..., 0]
        return R[..., 1] / R[..., 0] / base[..., None]
    obs = kap(R.sum(0), B.sum(0))
    W = np.random.default_rng(a.seed).multinomial(len(R), [1 / len(R)] * len(R), size=a.boot)
    se = np.std(kap(np.tensordot(W, R, (1, 0)), W @ B), axis=0, ddof=1)
    Rs = R.sum(0)
    pv = np.stack([Rs[:, 2] / Rs[:, 3], Rs[:, 4] / Rs[:, 5]], 1)    # per-variant predictions
    bad = int((Rs[:, 0] - Rs[:, 3]).max())
    if bad: print(f"note: {bad} singletons had an impossible (age, count) under the model and were skipped")

    print(f"\narm={a.arm}  reps={len(R)}  mean V_G={vg:.3f}  "
          f"lam_nom={lams[0]:.4g}  lam_eff={lams[1]:.4g}")
    hdr = f"{'f':>7}{'singletons':>12}{'observed kappa':>20}{'per-variant w':>22}{'analytic kappa':>22}"
    print(hdr + "\n" + " " * 39 + f"{'(nom / eff)':>22}{'(nom / eff)':>22}")
    out = []
    for i, f in enumerate(F):
        an = [Lineage(N, l, 6000).kappa(f) if l > 0 else 1.0 for l in lams]
        print(f"{f:7.3f}{int(R.sum(0)[i, 0]):12d}{obs[i]:12.4f} ± {se[i]:.4f}"
              f"{pv[i, 0]:13.4f} / {pv[i, 1]:.4f}{an[0]:13.4f} / {an[1]:.4f}")
        out.append(dict(arm=a.arm, f=f, reps=len(R), singletons=int(R.sum(0)[i, 0]),
                        observed=obs[i], observed_se=se[i], pervariant_nom=pv[i, 0],
                        pervariant_eff=pv[i, 1], analytic_nom=an[0], analytic_eff=an[1],
                        lam_nom=lams[0], lam_eff=lams[1], mean_vg=vg))
    with open(f"kg_{a.arm}_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader(); w.writerows(out)
    print(f"\nwrote kg_{a.arm}_summary.tsv")


if __name__ == "__main__":
    main()
