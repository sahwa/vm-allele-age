#!/usr/bin/env python3
"""Fixed-size, fixed-age fastDTWF vs independent direct-selection Monte Carlo.

A new mutation starts at one of H haploid copies at age t=0. At each
subsequent generation, selection acts in a random-mating diploid population
with fitnesses 1, 1-s_het, 1-s_hom, followed by binomial Wright-Fisher drift.
We sample h haploid copies without replacement at the present.
Births are uniform over integer ages 0..T (constant mutation arrival).

The fastDTWF calculation is deterministic (up to numerical approximations).
The Monte Carlo uses independent binomial transitions.
"""
import argparse
import csv
import time
import numpy as np
from scipy.stats import hypergeom, binom
from numpy.polynomial.hermite import hermgauss


def save_tsv(path, rows):
    with open(path, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def wf_prediction(H, h, T, sd, lam, nq, tv_sd, row_eps):
    import torch
    import fastDTWF as fd
    torch.set_num_threads(1)
    x, gh = hermgauss(nq)
    beta = np.sqrt(2) * sd * x
    weights = gh / np.sqrt(np.pi)
    # Exact hypergeometric observation kernel for MAC=1.
    obs = torch.tensor(hypergeom.pmf(1, H, np.arange(H + 1), h),
                       dtype=torch.float64)
    likelihood = np.zeros((nq, T + 1))
    zero = torch.tensor(0., dtype=torch.float64)
    for j, b in enumerate(beta):
        # s = beta^2 / (2 V_S), with lambda = sd^2 / V_S.
        shet = float(lam * b * b / (2 * sd * sd))
        shom = min(2 * shet, 1.)
        p = fd.wright_fisher_ps_mutate_first(
            pop_size=H, mu_0_to_1=zero, mu_1_to_0=zero,
            s_het=torch.tensor(shet, dtype=torch.float64),
            s_hom=torch.tensor(shom, dtype=torch.float64))
        idx = fd.coarse_grain(p, H, tv_sd, False, False)
        vec = torch.zeros(H + 1, dtype=torch.float64)
        vec[1] = 1.
        likelihood[j, 0] = float(torch.dot(vec, obs))
        for t in range(1, T + 1):
            vec = fd.mat_multiply(vec=vec, index_sets=idx, p_list=p,
                                  pop_size=H, row_eps=row_eps,
                                  no_fix=False, sfs=False)
            likelihood[j, t] = float(torch.dot(vec, obs))
        print(f'fastDTWF effect node {j + 1}/{nq} complete', flush=True)
    a = np.sum(weights[:, None] * likelihood, axis=0)
    b = np.sum(weights[:, None] * (beta[:, None] ** 2 / sd ** 2)
               * likelihood, axis=0)
    kappa_t = np.divide(b, a, out=np.full_like(b, np.nan), where=a > 0)
    kappa = b.sum() / a.sum()  # constant birth count at each age
    return a, kappa_t, kappa



def exact_prediction(H, h, T, sd, lam, nq):
    """Dense, exact finite-population WF benchmark; small H only."""
    if H > 250:
        raise ValueError('Exact dense calculation restricted to H <= 250')
    x, gh = hermgauss(nq)
    beta = np.sqrt(2) * sd * x
    weights = gh / np.sqrt(np.pi)
    obs = hypergeom.pmf(1, H, np.arange(H + 1), h)
    q = np.arange(H + 1) / H
    lik = np.zeros((nq, T + 1))
    for j, b in enumerate(beta):
        sh = lam * b * b / (2 * sd * sd)
        sm = min(2 * sh, 1.)
        aa = (1 - q) ** 2
        bb = 2 * q * (1 - q) * (1 - sh)
        cc = q ** 2 * (1 - sm)
        pp = (bb / 2 + cc) / (aa + bb + cc)
        trans = binom.pmf(np.arange(H + 1)[None, :], H, pp[:, None])
        v = np.zeros(H + 1)
        v[1] = 1.
        lik[j, 0] = v @ obs
        for t in range(1, T + 1):
            v = v @ trans
            lik[j, t] = v @ obs
    a = np.sum(weights[:, None] * lik, axis=0)
    b = np.sum(weights[:, None] * (beta[:, None] ** 2 / sd ** 2)
               * lik, axis=0)
    return b.sum() / a.sum()


def direct_mc(H, h, T, sd, lam, draws, seed):
    rng = np.random.default_rng(seed)
    ages = rng.integers(0, T + 1, size=draws)
    beta = rng.normal(0., sd, size=draws)
    s = lam * beta ** 2 / (2 * sd ** 2)
    s_het = np.minimum(s, 1.)
    s_hom = np.minimum(2 * s, 1.)
    counts = np.ones(draws, dtype=np.int32)
    for g in range(1, T + 1):
        ids = np.flatnonzero(ages >= g)
        q = counts[ids] / H
        a = (1 - q) ** 2
        b = 2 * q * (1 - q) * (1 - s_het[ids])
        c = q ** 2 * (1 - s_hom[ids])
        p = (b / 2 + c) / (a + b + c)
        counts[ids] = rng.binomial(H, p)
    mac = rng.hypergeometric(counts, H - counts, h)
    keep = mac == 1
    if not keep.any():
        raise RuntimeError('No sample singletons; increase --draws')
    z = beta ** 2
    # Ratio of two sample means: mean(beta^2 | MAC=1)/mean(beta^2 at birth)
    u = z * keep
    means = np.array([u.mean(), keep.mean(), z.mean()])
    kappa = means[0] / (means[1] * means[2])
    grad = np.array([1 / (means[1] * means[2]),
                     -kappa / means[1], -kappa / means[2]])
    influence = (np.column_stack([u, keep.astype(float), z]) - means) @ grad
    se = influence.std(ddof=1) / np.sqrt(draws)
    by_age = []
    for t in range(T + 1):
        sel = keep & (ages == t)
        by_age.append((int(sel.sum()), z[sel].mean() / sd ** 2 if sel.any() else np.nan))
    return kappa, se, int(keep.sum()), by_age


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--haploid-size', type=int, default=400,
                   help='total autosomal gene copies, i.e. 2*N_diploid')
    p.add_argument('--sample-haps', type=int, default=40)
    p.add_argument('--max-age', type=int, default=40)
    p.add_argument('--lambda-value', type=float, default=.01)
    p.add_argument('--sd', type=float, default=.1)
    p.add_argument('--quadrature', type=int, default=16)
    p.add_argument('--draws', type=int, default=200000)
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--tv-sd', type=float, default=.05)
    p.add_argument('--row-eps', type=float, default=1e-10)
    p.add_argument('--prefix', default='wf_pilot')
    p.add_argument('--mc-only', action='store_true')
    p.add_argument('--exact-check', action='store_true',
                   help='also compute exact dense WF (H <= 250)')
    p.add_argument('--exact-only', action='store_true',
                   help='exact dense WF without fastDTWF (H <= 250)')
    args = p.parse_args()
    H, h, T = args.haploid_size, args.sample_haps, args.max_age
    if H < 2 or not 0 < h <= H or T < 0 or args.sd <= 0 or args.lambda_value < 0:
        p.error('Invalid population/sample/age/effect/selection settings')
    if H > 100000 and not (args.mc_only or args.exact_only):
        p.error('Start with <=100,000 haploid copies; benchmark scaling first')
    print(f'H={H}, h={h}, f={h/H:.3g}, max_age={T}, lambda={args.lambda_value}')
    start = time.time()
    pred = None
    if not (args.mc_only or args.exact_only):
        p_m1, wt, pred = wf_prediction(H, h, T, args.sd, args.lambda_value,
                                       args.quadrature, args.tv_sd, args.row_eps)
        print(f'fastDTWF kappa: {pred:.6f}  ({time.time()-start:.1f}s)', flush=True)
    exact = None
    if args.exact_check or args.exact_only:
        exact = exact_prediction(H, h, T, args.sd, args.lambda_value,
                                 args.quadrature)
        print(f'Exact dense WF kappa: {exact:.6f}', flush=True)
        if pred is not None:
            print(f'fastDTWF - exact: {pred-exact:+.6f}', flush=True)
    mc, se, n_sing, by_age = direct_mc(H, h, T, args.sd, args.lambda_value,
                                        args.draws, args.seed)
    print(f'Direct MC kappa: {mc:.6f} +/- {se:.6f} (SE); '
          f'{n_sing:,} sample singletons', flush=True)
    if pred is not None:
        print(f'MC - fastDTWF: {mc-pred:+.6f} ({(mc-pred)/se:+.2f} MC SE)')
    if exact is not None:
        print(f'MC - exact: {mc-exact:+.6f} ({(mc-exact)/se:+.2f} MC SE)')
    rows = []
    for t, (n, empirical) in enumerate(by_age):
        rows.append(dict(age=t, mc_singletons=n, mc_w=empirical,
                         wf_singleton_probability=p_m1[t] if pred is not None else np.nan,
                         wf_w=wt[t] if pred is not None else np.nan))
    save_tsv(args.prefix + '_by_age.tsv', rows)
    save_tsv(args.prefix + '_summary.tsv', [dict(
        H=H, sample_haps=h, max_age=T, lam=args.lambda_value,
        wf_kappa=pred, exact_kappa=exact, mc_kappa=mc, mc_se=se,
        mc_singletons=n_sing)])
    print('Wrote', args.prefix + '_by_age.tsv and', args.prefix + '_summary.tsv')


if __name__ == '__main__':
    main()
