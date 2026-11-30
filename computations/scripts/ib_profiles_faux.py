#!/usr/bin/env python3
"""Interior-boundary A-assortativity profiles for the faux Add Health networks.

Stratifying partition P = Race. Attributes A = Sex, Grade (categorical).
Node v is a boundary node if it has at least one incident arc (in or out)
to a node of another race; otherwise interior (isolates are interior).
Arc types: II, IB, BI, BB (source type, target type). Undirected edges are
used in both orientations, so IB and BI coincide there.
For each type T, Newman's categorical assortativity r_T is computed on arcs
of type T; 'all' is the scalar coefficient. Significance: permutation test
shuffling A over nodes (graph and race partition fixed), two-sided p.

Usage (from project root):
  python3 computations/scripts/ib_profiles_faux.py data/raw/addhealth_faux \
      computations/outputs/addhealth_faux 5000
"""
import sys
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
TYPES = ["all", "II", "IB", "BI", "BB"]
rng = np.random.default_rng(20261130)


def r_cat(x, y, K):
    """Newman's assortativity coefficient for a categorical attribute."""
    if len(x) == 0:
        return np.nan
    e = np.bincount(x * K + y, minlength=K * K).reshape(K, K) / len(x)
    s = e.sum(1) @ e.sum(0)
    return (np.trace(e) - s) / (1 - s) if s < 1 else np.nan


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
    if not directed:
        s, t = np.r_[s, t], np.r_[t, s]

    race = nodes["race"].astype(str).to_numpy()
    cross = race[s] != race[t]
    bnd = np.zeros(n, dtype=bool)
    bnd[s[cross]] = True
    bnd[t[cross]] = True
    typ = np.char.add(np.where(bnd[s], "B", "I"), np.where(bnd[t], "B", "I"))

    for attr in ["sex", "grade"]:
        codes, uniq = pd.factorize(nodes[attr])  # missing -> -1
        K = len(uniq)
        ok = (codes[s] >= 0) & (codes[t] >= 0)
        S, T, TY = s[ok], t[ok], typ[ok]
        masks = {k: (np.ones(len(S), bool) if k == "all" else TY == k) for k in TYPES}
        obs = {k: r_cat(codes[S[m]], codes[T[m]], K) for k, m in masks.items()}

        null = {k: np.empty(NPERM) for k in TYPES}
        vidx = np.where(codes >= 0)[0]
        for p in range(NPERM):
            c = codes.copy()
            c[vidx] = rng.permutation(codes[vidx])
            for k, m in masks.items():
                null[k][p] = r_cat(c[S[m]], c[T[m]], K)

        for k, m in masks.items():
            nl = null[k]
            mu, sd = np.nanmean(nl), np.nanstd(nl)
            if np.isnan(obs[k]):
                pval = z = np.nan
            else:
                pval = (1 + np.sum(np.abs(nl - mu) >= abs(obs[k] - mu))) / (NPERM + 1)
                z = (obs[k] - mu) / sd if sd > 0 else np.nan
            rows.append(dict(
                network=net, directed=directed, attribute=attr, type=k,
                n_nodes=n, n_boundary=int(bnd.sum()), arcs=int(m.sum()),
                weight=m.sum() / len(S), r=obs[k], null_mean=mu, z=z, p=pval,
            ))

res = pd.DataFrame(rows)
res.to_csv(OUT / "ib_profiles_race_partition.csv", index=False)
pd.set_option("display.width", 200)
print(res.round(4).to_string(index=False))
