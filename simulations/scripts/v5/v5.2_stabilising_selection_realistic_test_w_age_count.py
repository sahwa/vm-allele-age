#!/usr/bin/env python3
"""SLiM age x count summaries of E[beta^2] vs the first-order prediction.

Each replicate's extract is cached in <prefix>_cache/<rep>.npz. Re-running skips
replicates already cached, so it only processes new (or newly finished) trees.
Use --redo to force re-extraction; omit DIR to summarise from the cache alone.
"""
import argparse, csv, glob, os, re
import numpy as np
import tskit

AGES = [("0", 0, 1), ("1-4", 1, 5), ("5-9", 5, 10), ("10-19", 10, 20), ("20-39", 20, 40),
        ("40-79", 40, 80), ("80-159", 80, 160), ("160-499", 160, 500), ("500+", 500, np.inf)]
COUNTS = [("1", 1, 2), ("2", 2, 3), ("3-5", 3, 6), ("6-10", 6, 11), ("11-20", 11, 21),
          ("21-50", 21, 51), ("51-100", 51, 101), ("101-500", 101, 501), ("501+", 501, np.inf)]
A_LO = np.array([lo for _, lo, _ in AGES])
C_LO = np.array([lo for _, lo, _ in COUNTS])
STATS = ["n", "sum_beta", "sum_beta2", "sum_age", "sum_pred_nm1", "sum_pred_n"]


def read_birth(stem):
    with open(stem + ".birth.tsv", newline="") as f:
        d = next(csv.DictReader(f, delimiter="\t"))
    return np.array([float(d["n_birth"]), float(d["sum_beta2"])])


def extract(path, end_tick, lam):
    ts = tskit.load(path)
    a = np.zeros((len(AGES), len(COUNTS), len(STATS)))
    for v in ts.variants():
        if len(v.site.mutations) != 1:
            continue
        try:
            ml = v.site.mutations[0].metadata["mutation_list"]
            if len(ml) != 1:
                continue
            beta, age = float(ml[0]["selection_coeff"]), end_tick - int(ml[0]["slim_time"])
        except (KeyError, TypeError, ValueError, IndexError):
            continue
        n = int(np.count_nonzero(v.genotypes))
        if not np.isfinite(beta) or age < 0 or not 1 <= n < ts.num_samples:
            continue
        ai = np.searchsorted(A_LO, age, side="right") - 1      # bins are contiguous from 0
        ci = np.searchsorted(C_LO, n, side="right") - 1        # ... and from 1
        a[ai, ci] += [1, beta, beta**2, age, 1 / (1 + lam * (n - 1)), 1 / (1 + lam * n)]
    return a


def stats(a, birth):
    """obs, pred(n-1), pred(n), mean_age for pooled (2-D birth: bootstrap) arrays."""
    with np.errstate(divide="ignore", invalid="ignore"):
        base = birth[..., 1] / birth[..., 0]
        base = base[..., None, None] if np.ndim(base) else base
        n = a[..., 0]
        return a[..., 2] / n / base, a[..., 4] / n, a[..., 5] / n, a[..., 3] / n


def se(x):
    x = np.asarray(x)[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def save_tsv(path, rows):
    if rows:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("directory", nargs="?")
    p.add_argument("--arm", default="realistic")
    p.add_argument("--vs", type=float, default=5.)
    p.add_argument("--mean-effect", type=float, default=0.)
    p.add_argument("--sd-effect", type=float, default=.1)
    p.add_argument("--neutral", action="store_true")
    p.add_argument("--end-tick", type=int, default=75000)
    p.add_argument("--boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--prefix", default=None)
    p.add_argument("--redo", action="store_true", help="re-extract even if cached")
    args = p.parse_args()

    prefix = args.prefix or "w_" + args.arm
    cache = prefix + "_cache"
    os.makedirs(cache, exist_ok=True)
    lam = 0. if args.neutral else (args.mean_effect**2 + args.sd_effect**2) / args.vs

    # ---- extract new replicates, skipping cached ones ------------------------------
    if args.directory:
        pat = re.compile(re.escape(args.arm) + r"_rep\d+\.trees")
        for f in sorted(glob.glob(os.path.join(args.directory, args.arm + "_rep*.trees"))):
            name, stem = os.path.basename(f)[:-6], f[:-6]
            cf = os.path.join(cache, name + ".npz")
            if not pat.fullmatch(os.path.basename(f)) or not os.path.isfile(stem + ".birth.tsv"):
                continue
            if os.path.isfile(cf) and not args.redo:
                with np.load(cf) as d:
                    if np.isclose(float(d["lam"]), lam):
                        continue                                  # already done
                print(name, "cached with different lambda -> re-extracting", flush=True)
            try:
                a = extract(f, args.end_tick, lam)
            except Exception as e:                                # e.g. still being written
                print(name, "skipped:", e, flush=True)
                continue
            np.savez_compressed(cf, a=a, birth=read_birth(stem), lam=lam)
            print(name, "extracted", flush=True)

    # ---- load everything in the cache -------------------------------------------------
    files = sorted(glob.glob(os.path.join(cache, "*.npz")))
    if not files:
        p.error(f"nothing cached in {cache}/ (give DIR to extract)")
    names = [os.path.basename(f)[:-4] for f in files]
    loaded = [np.load(f) for f in files]
    runs = np.stack([d["a"] for d in loaded])
    births = np.stack([d["birth"] for d in loaded])
    lams = {float(d["lam"]) for d in loaded}
    if len(lams) > 1:
        p.error(f"cache mixes lambda values {lams}; rerun with --redo")
    lam = lams.pop()

    # ---- per-replicate sufficient statistics ------------------------------------------
    save_tsv(prefix + "_per_run.tsv", [
        dict(rep=nm, age=AGES[i][0], ac=COUNTS[j][0], **dict(zip(STATS, runs[r, i, j])),
             birth_n=births[r, 0], birth_sum_beta2=births[r, 1])
        for r, nm in enumerate(names) for i in range(len(AGES)) for j in range(len(COUNTS))
        if runs[r, i, j, 0]])

    # ---- pooled estimates + bootstrap over replicates ------------------------------
    pooled, bpool = runs.sum(0), births.sum(0)
    obs, p1, p2, mean_age = stats(pooled, bpool)
    w = np.random.default_rng(args.seed).multinomial(len(runs), [1 / len(runs)] * len(runs),
                                                      size=args.boot)
    bo, bp1, bp2, _ = stats(np.tensordot(w, runs, axes=(1, 0)), w @ births)
    r1, r2, br1, br2 = obs - p1, obs - p2, bo - bp1, bo - bp2
    ref = [x[0] for x in AGES].index("10-19")
    age_delta, boot_delta = r1 - r1[ref], br1 - br1[:, ref:ref + 1]

    save_tsv(prefix + "_summary.tsv", [
        dict(age=AGES[i][0], ac=COUNTS[j][0], n=int(pooled[i, j, 0]), mean_age=mean_age[i, j],
             observed=obs[i, j], observed_se=se(bo[:, i, j]),
             pred_nm1=p1[i, j], pred_n=p2[i, j],
             residual_nm1=r1[i, j], residual_nm1_se=se(br1[:, i, j]),
             residual_n=r2[i, j], residual_n_se=se(br2[:, i, j]),
             age_delta_vs_10_19=age_delta[i, j], age_delta_se=se(boot_delta[:, i, j]))
        for i in range(len(AGES)) for j in range(len(COUNTS)) if pooled[i, j, 0]])

    print(f"Arm={args.arm}; lambda={lam:.5g}; {len(runs)} replicates "
          f"-> {prefix}_summary.tsv, {prefix}_per_run.tsv (cache: {cache}/)")


if __name__ == "__main__":
    main()
