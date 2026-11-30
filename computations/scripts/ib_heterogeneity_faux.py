#!/usr/bin/env python3
"""Heterogeneity test for interior-boundary A-assortativity profiles
(faux Add Health networks; stratifying partition P = Race; A = Sex, Grade).

H0: the A-mixing pattern is the same on all arc types (II, IB, BI, BB).
Null: arc-type labels are permuted over arcs (type counts fixed), keeping
every arc and its (A_u, A_v) pair fixed, so the scalar r is preserved exactly.
Directed networks: types II, IB, BI, BB, r on oriented arcs.
Undirected networks: types II, IB (mixed edges), BB, r on symmetrised edges.

Statistics:
  Q = sum_T w_T (r_T - rbar)^2   (omnibus, one-sided)
  r_T - r_T'                     (all pairs, two-sided, Holm-adjusted)

Usage (from project root):
  python3 computations/scripts/ib_heterogeneity_faux.py data/raw/addhealth_faux \
      computations/outputs/addhealth_faux 5000
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path(sys.argv[1])
OUT = Path(sys.argv[2])
NPERM = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
OUT.mkdir(parents=True, exist_ok=True)

NETS = {
    "faux_mesa_high": False,
    "faux_magnolia_high": False,
    "faux_dixon_high": True,
    "faux_desert_high": True,
}
rng = np.random.default_rng(20261130)


def r_cat(x, y, K):
    if len(x) == 0:
        return np.nan
    e = np.bincount(x * K + y, minlength=K * K).reshape(K, K) / len(x)
    s = e.sum(1) @ e.sum(0)
    return (np.trace(e) - s) / (1 - s) if s < 1 else np.nan


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    m = len(p)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj


rows = []
for net, directed in NETS.items():
    nodes = pd.read_csv(RAW / f"{net}_nodes.csv")
    edges = pd.read_csv(RAW / f"{net}_edges.csv")
    nodes.columns = [c.lower() for c in nodes.columns]
    n = len(nodes)
    idx = {v: i for i, v in enumerate(nodes["id"])}
    s = edges["source"].map(idx).to_numpy()
    t = edges["target"].map(idx).to_numpy()
    keep = s != t
    s, t = s[keep], t[keep]

    race = nodes["race"].astype(str).to_numpy()
    cross = race[s] != race[t]
    bnd = np.zeros(n, dtype=bool)
    bnd[s[cross]] = True
    bnd[t[cross]] = True
    ts = np.where(bnd[s], "B", "I")
    tt = np.where(bnd[t], "B", "I")
    if directed:
        lab = np.char.add(ts, tt)
        types = ["II", "IB", "BI", "BB"]
    else:
        lab = np.where(ts == tt, np.char.add(ts, tt), "IB")
        types = ["II", "IB", "BB"]
    pairs = list(combinations(types, 2))

    for attr in ["sex", "grade"]:
        codes, uniq = pd.factorize(nodes[attr])
        K = len(uniq)
        ok = (codes[s] >= 0) & (codes[t] >= 0)
        x, y, L = codes[s[ok]], codes[t[ok]], lab[ok]

        def profile(labels):
            r, w = {}, {}
            for T in types:
                m = labels == T
                w[T] = m.mean()
                if directed:
                    r[T] = r_cat(x[m], y[m], K)
                else:
                    r[T] = r_cat(np.r_[x[m], y[m]], np.r_[y[m], x[m]], K)
            return r, w

        def stats(r, w):
            v = [T for T in types if not np.isnan(r[T])]
            W = np.array([w[T] for T in v])
            R = np.array([r[T] for T in v])
            rbar = (W @ R) / W.sum()
            out = {"Q": float(W @ (R - rbar) ** 2)}
            for a, b in pairs:
                out[f"{b}-{a}"] = r[b] - r[a]
            return out

        r_obs, w_obs = profile(L)
        obs = stats(r_obs, w_obs)
        null = {k: np.empty(NPERM) for k in obs}
        for p in range(NPERM):
            st = stats(*profile(rng.permutation(L)))
            for k in obs:
                null[k][p] = st[k]

        res = []
        for k, o in obs.items():
            nl = null[k]
            mu, sd = np.nanmean(nl), np.nanstd(nl)
            if k == "Q":
                pv = (1 + np.sum(nl >= o)) / (NPERM + 1)
            else:
                pv = (1 + np.sum(np.abs(nl - mu) >= abs(o - mu))) / (NPERM + 1)
            res.append(dict(network=net, directed=directed, attribute=attr,
                            contrast=k, obs=o, null_mean=mu,
                            z=(o - mu) / sd if sd > 0 else np.nan, p=pv))
        pw = [i for i, d in enumerate(res) if d["contrast"] != "Q"]
        adj = holm([res[i]["p"] for i in pw])
        for i, a in zip(pw, adj):
            res[i]["p_holm"] = a
        res[0]["p_holm"] = res[0]["p"]
        rows.extend(res)

out = pd.DataFrame(rows)
out.to_csv(OUT / "ib_heterogeneity_race_partition.csv", index=False)
pd.set_option("display.width", 200)
print(out.round(4).to_string(index=False))
