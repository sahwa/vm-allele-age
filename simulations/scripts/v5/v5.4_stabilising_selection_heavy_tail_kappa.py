#!/usr/bin/env python3
"""Arm C: observed vs predicted singleton bias when fitness effects come from the Simons DFE.

    python3 kappa_armC.py DIR --arm bulk [--fractions 0.007,0.07] [--s-file simulated_s_001.csv]

No effect sizes are simulated. For a coupling tau (|beta| ∝ s^tau, beta^2 = c s^(2 tau) chi2_1):
    kappa_tau = E[s^(2 tau) | sample singleton] / E[s^(2 tau) among all new mutations]
tau = 0 is "trait effect unrelated to fitness" (kappa = 1); tau = 0.5 is the Simons model.

Per replicate (cached in kc_<arm>_cache/; finished replicates are skipped):
  subsample the final generation at each fraction f; for sample counts k = 1..10 keep
  count and sum s^(2 tau)  (k = 1 gives kappa; k = 1..10 is the count gradient).
Per arm: pooled kappa_tau with bootstrap SE over replicates, and the analytic prediction from
the simulated demography, f and the DFE spec alone (what we would quote for UKB).
"""
import argparse, csv, glob, os, zlib
import numpy as np
from scipy.special import logsumexp

TAUS = np.array([0.0, 0.1, 0.25, 0.4, 0.5])
KMAX = 10


# ------------------------------------------------------------------ theory
def log_L(N, shet, f):
    """log sum_t N_t P(sample singleton | s_het, born t generations ago); Kendall / geometric law.
    N[tau] = population size tau generations before present."""
    T = len(N) - 2
    C = np.concatenate([[0.], np.cumsum(np.log(N[:T] / N[1:T + 1]))])
    out = np.empty(len(shet))
    for i0 in range(0, len(shet), 20):                         # chunks keep memory small
        s = shet[i0:i0 + 20, None]; u = np.arange(1, T + 1)[None, :]
        logR = np.logaddexp.accumulate(C[1:T + 1][None, :] - s * u, axis=1)
        lognbar = np.logaddexp(0, np.log(.5) + logR)
        logS = C[None, 1:T + 1] - s * u - lognbar
        lf = np.log(f) + lognbar; l1 = np.logaddexp(0, lf)
        out[i0:i0 + 20] = logsumexp(np.log(N[1:T + 1])[None, :] + logS - l1 + (lf - l1), axis=1)
    return out


def draw_dfe(meta, s_file, n=400_000, seed=1):
    """the same DFE as the SLiM script (s in Simons units: heterozygote cost s/2)"""
    rng = np.random.default_rng(seed)
    vals = np.loadtxt(s_file, skiprows=1); vals = vals[vals > 0]
    s = rng.choice(vals, n)
    frac, tail = float(meta["tail_frac"]), meta["tail"]
    if frac > 0:
        m = rng.random(n) < frac
        if tail == "logunif":
            s[m] = 10 ** rng.uniform(np.log10(float(meta["tail_lo"])), np.log10(float(meta["tail_hi"])), m.sum())
        elif tail == "agarwal":
            s[m] = 2 * np.exp(rng.normal(np.log(float(meta["lof_med"])), float(meta["lof_sdlog"]), m.sum()))
    return np.minimum(s, float(meta["s_max"]))


def predict(N, s, f, taus=TAUS, nbin=150):
    """analytic kappa_tau for sample singletons, on a log grid of s"""
    e = np.logspace(np.log10(s.min()), np.log10(s.max()) + 1e-9, nbin + 1)
    i = np.clip(np.digitize(s, e) - 1, 0, nbin - 1)
    w = np.bincount(i, minlength=nbin).astype(float); keep = w > 0
    g = np.array([s[i == b].mean() for b in np.flatnonzero(keep)]); w = w[keep]
    lL = log_L(N, g / 2, f)
    out = []
    for tau in taus:
        b = w * g ** (2 * tau)
        out.append(np.exp(logsumexp(lL, b=b) - np.log(b.sum()) - logsumexp(lL, b=w) + np.log(w.sum())))
    return np.array(out)


# ------------------------------------------------------------------ simulation side
def read_kv(path):
    with open(path, newline="") as fh:
        return next(csv.DictReader(fh, delimiter="\t"))


def read_demog(path):
    d = np.loadtxt(path, skiprows=1)
    N = d[np.argsort(d[:, 0]), 1]
    return np.concatenate([N, np.full(2, N[-1])])


def extract(trees, fractions, rng):
    """per fraction: array [KMAX, 1 + len(TAUS)] = count and sum s^(2 tau) by sample count k"""
    import tskit
    ts = tskit.load(trees)
    samp = ts.samples(); ind = ts.tables.nodes.individual[samp]; uind = np.unique(ind)
    out = []
    for f in fractions:
        pick = rng.choice(uind, max(1, int(round(f * len(uind)))), replace=False)
        sub = samp[np.isin(ind, pick)]
        acc = np.zeros((KMAX, 1 + len(TAUS)))
        for tree in ts.trees(tracked_samples=sub):
            for site in tree.sites():
                if len(site.mutations) != 1:
                    continue
                m = site.mutations[0]
                ml = m.metadata.get("mutation_list") if isinstance(m.metadata, dict) else None
                if not ml or len(ml) != 1:
                    continue
                k = tree.num_tracked_samples(m.node)
                if 1 <= k <= KMAX and tree.num_samples(m.node) < len(samp):
                    s = -float(ml[0]["selection_coeff"])
                    acc[k - 1] += np.concatenate([[1.0], s ** (2 * TAUS)])
        out.append(acc)
    return np.stack(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("directory", nargs="?")
    p.add_argument("--arm", required=True)
    p.add_argument("--fractions", default="0.007,0.07")
    p.add_argument("--s-file", default=None, help="DFE file (default: as recorded in meta.tsv)")
    p.add_argument("--boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--redo", action="store_true")
    a = p.parse_args()
    F = [float(x) for x in a.fractions.split(",")]
    cache = f"kc_{a.arm}_cache"; os.makedirs(cache, exist_ok=True)

    if a.directory:
        for tr in sorted(glob.glob(os.path.join(a.directory, f"{a.arm}_rep*.trees"))):
            stem, name = tr[:-6], os.path.basename(tr)[:-6]
            cf = os.path.join(cache, name + ".npz")
            if os.path.isfile(cf) and not a.redo:
                continue
            if not all(os.path.isfile(stem + x) for x in (".birth.tsv", ".meta.tsv", ".demog.tsv")):
                continue
            try:
                acc = extract(tr, F, np.random.default_rng(a.seed + zlib.crc32(name.encode())))
            except Exception as e:
                print(name, "skipped:", e, flush=True); continue
            b = read_kv(stem + ".birth.tsv")
            sums = [float(v) for k_, v in b.items() if k_.startswith("sum_s2tau_")]   # same order as TAUS
            assert len(sums) == len(TAUS), b.keys()
            birth = np.array([float(b["n_birth"])] + sums)
            np.savez(cf, acc=acc, birth=birth, N=read_demog(stem + ".demog.tsv"),
                     meta=np.array(list(read_kv(stem + ".meta.tsv").items())))
            print(f"{name}: singletons per f {[int(x[0, 0]) for x in acc]}", flush=True)

    files = sorted(glob.glob(os.path.join(cache, "*.npz")))
    if not files:
        p.error("nothing extracted yet")
    D = [np.load(f) for f in files]
    A = np.stack([d["acc"] for d in D])            # reps x fractions x k x [n, sums...]
    B = np.stack([d["birth"] for d in D])          # reps x [n, sums...]
    N, meta = D[0]["N"], dict(D[0]["meta"])
    s_file = a.s_file or meta["s_file"]

    def kap(A, B, k=0):                           # k = 0 -> singletons
        base = B[..., 1:] / B[..., :1]
        return A[..., k, 1:] / A[..., k, :1] / base[..., None, :]
    obs = kap(A.sum(0), B.sum(0))
    W = np.random.default_rng(a.seed).multinomial(len(A), [1 / len(A)] * len(A), size=a.boot)
    se = np.std(kap(np.tensordot(W, A, (1, 0)), W @ B), axis=0, ddof=1)
    s = draw_dfe(meta, s_file)
    pred = np.array([predict(N, s, f) for f in F])

    print(f"\narm={a.arm}  reps={len(A)}  tail={meta['tail']}  tail_frac={meta['tail_frac']}")
    print(f"{'f':>7}{'tau':>6}{'singletons':>12}{'observed kappa':>22}{'predicted':>11}")
    rows = []
    for i, f in enumerate(F):
        for j, t in enumerate(TAUS):
            print(f"{f:7.3f}{t:6.2f}{int(A.sum(0)[i, 0, 0]):12d}{obs[i, j]:13.4f} ± {se[i, j]:.4f}{pred[i, j]:11.4f}")
            rows.append(dict(arm=a.arm, f=f, tau=t, reps=len(A), singletons=int(A.sum(0)[i, 0, 0]),
                             observed=obs[i, j], observed_se=se[i, j], predicted=pred[i, j]))
    with open(f"kc_{a.arm}_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    # count gradient: mean s^(2 tau) by sample count, relative to birth (input for estimating tau)
    grad = A.sum(0)[..., 1:] / A.sum(0)[..., :1] / (B.sum(0)[1:] / B.sum(0)[0])
    with open(f"kc_{a.arm}_gradient.tsv", "w") as fh:
        fh.write("f\tk\tn\t" + "\t".join(f"kappa_tau{t:g}" for t in TAUS) + "\n")
        for i, f in enumerate(F):
            for k in range(KMAX):
                fh.write(f"{f}\t{k+1}\t{int(A.sum(0)[i, k, 0])}\t" + "\t".join(f"{x:.5f}" for x in grad[i, k]) + "\n")
    print(f"\nwrote kc_{a.arm}_summary.tsv and kc_{a.arm}_gradient.tsv")


if __name__ == "__main__":
    main()
