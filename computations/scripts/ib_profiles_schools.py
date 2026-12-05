#!/usr/bin/env python3
"""Interior-boundary (I-B) assortativity profiles for many networks (schools).

For every network found in DIR (files <name>_nodes.csv and <name>_edges.csv):
  * stratifying partition P = values of --partition (e.g. race);
    a node is BOUNDARY if it has at least one incident arc (in or out) to a
    node of another block, otherwise INTERIOR; nodes with a missing partition
    value are dropped with their ties;
  * for each attribute A in --attrs (e.g. sex grade):
      - Newman's categorical assortativity on all arcs and on each arc type
        II, IB, BI, BB, with node-permutation p-values (A shuffled over nodes);
      - heterogeneity across types: Q = sum_T w_T (r_T - rbar)^2 and all
        pairwise contrasts r_T - r_T', under arc-type-label permutation
        (scalar r preserved), Holm-adjusted;
      - adjusted Rand index (ARI) and normalized mutual information (NMI)
        between the partition P and the partition induced by A (node level,
        ignores ties).
Across networks: Spearman correlations of Q and of r_BB - r_II with ARI and
NMI, and a sign test of r_BB - r_II across networks.

Undirected networks (--undirected): each edge is used in both orientations,
so IB and BI coincide and are reported as IB.

Input:
  <name>_nodes.csv : column --id (default id) plus the partition/attribute columns
  <name>_edges.csv : columns --source, --target (default source, target)
Values listed in --missing (default: empty string, NA) are treated as missing.

Outputs (in OUT):
  ib_profiles.csv       network x attribute x type: r, p (node permutation)
  ib_heterogeneity.csv  network x attribute x contrast: Q / differences, p, Holm p
  partition_agreement.csv network x attribute: ARI, NMI, sizes
  across_networks.csv   Spearman correlations and sign test

Usage (from project root), e.g. on the faux networks:
  python3 computations/scripts/ib_profiles_schools.py \
      --dir data/raw/addhealth_faux --out computations/outputs/schools_faux \
      --partition race --attrs sex grade --nperm 2000
  (add --undirected for undirected networks)
"""
import argparse
import glob
import os
from itertools import combinations
from math import comb, log

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--dir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--partition", default="race")
ap.add_argument("--attrs", nargs="+", default=["sex", "grade"])
ap.add_argument("--id", default="id")
ap.add_argument("--source", default="source")
ap.add_argument("--target", default="target")
ap.add_argument("--undirected", action="store_true")
ap.add_argument("--missing", nargs="*", default=["", "NA", "nan"])
ap.add_argument("--nperm", type=int, default=2000)
ap.add_argument("--seed", type=int, default=20261205)
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)
rng = np.random.default_rng(args.seed)
MISSING = set(args.missing)


# ---------------------------------------------------------------- helpers
def r_cat(x, y, K):
    """Newman's assortativity coefficient for a categorical attribute."""
    if len(x) == 0:
        return np.nan
    e = np.bincount(x * K + y, minlength=K * K).reshape(K, K) / len(x)
    s = e.sum(1) @ e.sum(0)
    return (np.trace(e) - s) / (1 - s) if s < 1 else np.nan


def holm(p):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    order = ok[np.argsort(p[ok])]
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (len(order) - rank) * p[i])
        out[i] = min(1.0, run)
    return out


def ari(a, b):
    """Adjusted Rand index between two labelings (Hubert and Arabie 1985)."""
    _, ai = np.unique(a, return_inverse=True)
    _, bi = np.unique(b, return_inverse=True)
    ct = np.zeros((ai.max() + 1, bi.max() + 1))
    np.add.at(ct, (ai, bi), 1)
    n = len(a)
    s_ij = sum(comb(int(v), 2) for v in ct.ravel())
    s_a = sum(comb(int(v), 2) for v in ct.sum(1))
    s_b = sum(comb(int(v), 2) for v in ct.sum(0))
    expct = s_a * s_b / comb(n, 2)
    mx = (s_a + s_b) / 2
    return (s_ij - expct) / (mx - expct) if mx != expct else np.nan


def nmi(a, b):
    """Normalized mutual information, arithmetic-mean normalization."""
    _, ai = np.unique(a, return_inverse=True)
    _, bi = np.unique(b, return_inverse=True)
    ct = np.zeros((ai.max() + 1, bi.max() + 1))
    np.add.at(ct, (ai, bi), 1)
    p = ct / ct.sum()
    pa, pb = p.sum(1), p.sum(0)
    mi = sum(p[i, j] * log(p[i, j] / (pa[i] * pb[j]))
             for i in range(p.shape[0]) for j in range(p.shape[1]) if p[i, j] > 0)
    ha = -sum(v * log(v) for v in pa if v > 0)
    hb = -sum(v * log(v) for v in pb if v > 0)
    den = (ha + hb) / 2
    return mi / den if den > 0 else np.nan


def spearman(x, y):
    """Spearman rho with a two-sided permutation p-value (no scipy needed)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y))
    x, y = x[ok], y[ok]
    if len(x) < 4:
        return np.nan, np.nan, len(x)
    rx = pd.Series(x).rank().to_numpy()
    ry = pd.Series(y).rank().to_numpy()
    rho = np.corrcoef(rx, ry)[0, 1]
    null = np.array([np.corrcoef(rx, rng.permutation(ry))[0, 1] for _ in range(5000)])
    p = (1 + np.sum(np.abs(null) >= abs(rho))) / 5001
    return rho, p, len(x)


def sign_p(k, n):
    if n == 0:
        return np.nan
    tail = sum(comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def clean(col):
    s = col.astype(str).str.strip()
    return s.where(~s.isin(MISSING))


# ---------------------------------------------------------------- main loop
prof_rows, het_rows, agr_rows = [], [], []
node_files = sorted(glob.glob(os.path.join(args.dir, "*_nodes.csv")))
if not node_files:
    raise SystemExit(f"No *_nodes.csv files in {args.dir}")

for nf in node_files:
    name = os.path.basename(nf)[: -len("_nodes.csv")]
    ef = os.path.join(args.dir, f"{name}_edges.csv")
    if not os.path.exists(ef):
        print("skip (no edge file):", name)
        continue
    nodes = pd.read_csv(nf, dtype=str)
    edges = pd.read_csv(ef, dtype=str)
    nodes.columns = [c.lower() for c in nodes.columns]
    edges.columns = [c.lower() for c in edges.columns]
    pcol = args.partition.lower()

    part = clean(nodes[pcol])
    nodes = nodes[part.notna()].reset_index(drop=True)
    part = part[part.notna()].to_numpy()
    idx = {v: i for i, v in enumerate(nodes[args.id.lower()])}
    s = edges[args.source.lower()].map(idx)
    t = edges[args.target.lower()].map(idx)
    keep = s.notna() & t.notna()
    s, t = s[keep].astype(int).to_numpy(), t[keep].astype(int).to_numpy()
    keep = s != t
    s, t = s[keep], t[keep]
    n = len(nodes)

    cross = part[s] != part[t]
    bnd = np.zeros(n, bool)
    bnd[s[cross]] = True
    bnd[t[cross]] = True
    ts, tt = np.where(bnd[s], "B", "I"), np.where(bnd[t], "B", "I")
    if args.undirected:
        lab = np.where(ts == tt, np.char.add(ts, tt), "IB")
        types = ["II", "IB", "BB"]
    else:
        lab = np.char.add(ts, tt)
        types = ["II", "IB", "BI", "BB"]
    pairs = list(combinations(types, 2))

    for attr in args.attrs:
        a = clean(nodes[attr.lower()])
        codes, uniq = pd.factorize(a)  # missing -> -1
        K = len(uniq)
        ok = (codes[s] >= 0) & (codes[t] >= 0)
        S, T, L = s[ok], t[ok], lab[ok]

        # partition agreement (node level)
        m = codes >= 0
        agr_rows.append(dict(network=name, attribute=attr, n_nodes=n,
                             n_boundary=int(bnd.sum()), n_arcs=int(len(S)),
                             ari=ari(part[m], codes[m]), nmi=nmi(part[m], codes[m])))

        def xy(Sx, Tx, c):
            if args.undirected:
                return np.r_[c[Sx], c[Tx]], np.r_[c[Tx], c[Sx]]
            return c[Sx], c[Tx]

        def profile(c, labels):
            r = {"all": r_cat(*xy(S, T, c), K)}
            for Ty in types:
                mm = labels == Ty
                r[Ty] = r_cat(*xy(S[mm], T[mm], c), K)
            return r

        obs = profile(codes, L)

        # node permutation: each r_T against 0
        vidx = np.where(codes >= 0)[0]
        null = {k: np.empty(args.nperm) for k in obs}
        for p in range(args.nperm):
            c = codes.copy()
            c[vidx] = rng.permutation(codes[vidx])
            r = profile(c, L)
            for k in obs:
                null[k][p] = r[k]
        for k in ["all"] + types:
            nl = null[k]
            mu = np.nanmean(nl)
            pv = (np.nan if np.isnan(obs[k]) else
                  (1 + np.sum(np.abs(nl - mu) >= abs(obs[k] - mu))) / (args.nperm + 1))
            prof_rows.append(dict(network=name, attribute=attr, type=k,
                                  arcs=int(len(S)) if k == "all" else int((L == k).sum()),
                                  r=obs[k], null_mean=mu, p=pv))

        # arc-type permutation: heterogeneity
        def stats(labels):
            r = profile(codes, labels)
            w = np.array([(labels == Ty).mean() for Ty in types])
            R = np.array([r[Ty] for Ty in types])
            v = ~np.isnan(R)
            out = {}
            if v.sum() >= 2:
                rbar = (w[v] @ R[v]) / w[v].sum()
                out["Q"] = float(w[v] @ (R[v] - rbar) ** 2)
            else:
                out["Q"] = np.nan
            for x1, x2 in pairs:
                out[f"{x2}-{x1}"] = r[x2] - r[x1]
            return out

        o = stats(L)
        nl = {k: np.empty(args.nperm) for k in o}
        for p in range(args.nperm):
            st = stats(rng.permutation(L))
            for k in o:
                nl[k][p] = st[k]
        rows = []
        for k, v in o.items():
            mu = np.nanmean(nl[k])
            if np.isnan(v):
                pv = np.nan
            elif k == "Q":
                pv = (1 + np.sum(nl[k] >= v)) / (args.nperm + 1)
            else:
                pv = (1 + np.sum(np.abs(nl[k] - mu) >= abs(v - mu))) / (args.nperm + 1)
            rows.append(dict(network=name, attribute=attr, contrast=k, obs=v,
                             null_mean=mu, p=pv))
        adj = holm([d["p"] for d in rows[1:]])
        rows[0]["p_holm"] = rows[0]["p"]
        for d, h in zip(rows[1:], adj):
            d["p_holm"] = h
        het_rows.extend(rows)
    print("done", name, f"(n={n}, boundary={int(bnd.sum())}, arcs={len(s)})")

prof = pd.DataFrame(prof_rows)
het = pd.DataFrame(het_rows)
agr = pd.DataFrame(agr_rows)
prof.to_csv(os.path.join(args.out, "ib_profiles.csv"), index=False)
het.to_csv(os.path.join(args.out, "ib_heterogeneity.csv"), index=False)
agr.to_csv(os.path.join(args.out, "partition_agreement.csv"), index=False)

# ---------------------------------------------------------------- across networks
acr = []
for attr in args.attrs:
    h = het[het["attribute"] == attr]
    q = h[h["contrast"] == "Q"].set_index("network")["obs"]
    d = h[h["contrast"] == "BB-II"].set_index("network")["obs"]
    g = agr[agr["attribute"] == attr].set_index("network")
    for stat_name, stat in [("Q", q), ("BB-II", d)]:
        for meas in ["ari", "nmi"]:
            j = pd.concat([stat, g[meas]], axis=1, join="inner").dropna()
            rho, p, k = spearman(j.iloc[:, 0], j.iloc[:, 1])
            acr.append(dict(attribute=attr, test=f"spearman({stat_name},{meas})",
                            n_networks=k, value=rho, p=p))
    dd = d.dropna()
    npos, nneg = int((dd > 0).sum()), int((dd < 0).sum())
    acr.append(dict(attribute=attr, test="sign test BB-II > 0",
                    n_networks=npos + nneg, value=npos / max(1, npos + nneg),
                    p=sign_p(npos, npos + nneg)))
acr = pd.DataFrame(acr)
acr.to_csv(os.path.join(args.out, "across_networks.csv"), index=False)

pd.set_option("display.width", 200)
print(agr.round(3).to_string(index=False))
print(acr.round(4).to_string(index=False))
