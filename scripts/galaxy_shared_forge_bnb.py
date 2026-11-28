#!/usr/bin/env python3
"""Branch and bound for the shared-forge frame tolerance of the fixed-latency router.

Model (GETCHELL_V2.md, "All reduced circuits in B"): trunk i<j is commissioned by the forge of
its lower-index star on the heliocentric epoch-0 leaf; forge i has one frame-velocity error
delta_i, |delta_i| <= eps, shared by every trunk it owns.  To first order a closed walk W with
k turns of latency h returns after  k h + sum_i delta_i . S_i(W),  S_i(W) being the sum of the
signed chords of the trunks of W that i owns, so W fails first at  k h / sum_i |S_i(W)|.

The minimum over reduced closed walks is attained on a relay-simple circuit: a spur leaves
every S_i unchanged and costs two turns, and a walk through one relay twice splits there into
W1, W2 with k = k1 + k2 and S_i(W) = S_i(W1) + S_i(W2), so its ratio is at least the smaller
of the two.  On a relay-simple circuit  sum_i |S_i| = sum_e |D_e| - sum over relays h whose two
neighbours a, b both have larger index of (|D_ah| + |D_hb| - |D_ah + D_hb|),  which is additive
over turns.  Bellman-Ford over arrival states (a,h) with that turn cost is therefore a
relaxation: it also admits walks that revisit relays.

Each node forbids a set of directed trunk traversals and asks Bellman-Ford for a negative walk
at the incumbent speed.  No walk: the node is closed.  A relay-simple walk: a better circuit,
which becomes the incumbent.  Otherwise the walk either uses one trunk in both directions or
enters one relay along two different trunks; a simple circuit does at most one of each pair,
so the node splits in two.  If the stack empties the incumbent is the exact first-order
threshold.  On the 126-star sample the tree is deep (hundreds of forbidden traversals on one
branch) and the run recorded in reviews/ was stopped at its node limit with the incumbent
unimproved, so it supports the eleven-link circuit without proving it optimal.

Run:  uv run --with numpy python -u scripts/galaxy_shared_forge_bnb.py data/hyg_kinematic_stars.tsv 30000
"""
import sys
import time

import numpy as np

LY_PER_PC = 3.261563777
KMS = 299792.458
AU_PER_LY = 63241.07708426628


def load(path):
    X, V, hip = [], [], []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] != "B":
            continue
        hip.append(f[2])
        X.append([float(a) * LY_PER_PC for a in f[4:7]])
        V.append([float(a) * LY_PER_PC for a in f[7:10]])
    return hip, np.array(X), np.array(V)


def linear_ratio(cyc, D, hop):
    k = len(cyc)
    S = {}
    for x in range(k):
        h, b = cyc[x], cyc[(x + 1) % k]
        S[min(h, b)] = S.get(min(h, b), 0) + D[h, b]
    return k * hop / sum(float(np.linalg.norm(v)) for v in S.values())


hip, X, V = load(sys.argv[1]); n = len(X)
s = np.sqrt(1 - (V**2).sum(1))
D = np.zeros((n, n, 3))
for i in range(n):
    for j in range(i + 1, n):
        D[i, j] = s[j] * (X[j] - X[i]); D[j, i] = -D[i, j]
L = np.linalg.norm(D, axis=2); hop = 1382.0 / AU_PER_LY
idx = np.arange(n)
pair = np.zeros((n, n, n))
for h in range(n):
    m = idx > h
    tot = np.linalg.norm(D[:, h][:, None, :] + D[h][None, :, :], axis=2)
    pair[:, h, :] = np.where(m[:, None] & m[None, :], L[:, h][:, None] + L[h][None, :] - tot, 0.0)
bad = np.zeros((n, n, n), dtype=bool)
bad[idx, idx, :] = True; bad[:, idx, idx] = True; bad[idx, :, idx] = True
# start from the nine-link circuit that single-move local search stops at
best = [125, 124, 123, 122, 121, 120, 113, 114, 118]
def set_rho(cyc):
    global rho, base, best
    best = cyc
    rho = linear_ratio(cyc, D, hop) * (1 - 1e-10)
    base = hop - rho * L[None, :, :] + rho * pair; base[bad] = np.inf
set_rho(best)
print("start", best, f"{linear_ratio(best, D, hop) * KMS:.10f} km/s", flush=True)
hb = np.arange(n * n).reshape(n, n)
def negative_walk(forbid):
    cost = base
    if forbid:
        cost = base.copy()
        for (u, v) in forbid: cost[:, u, v] = np.inf
    P = np.zeros((n, n)); pred = np.full(n * n, -1, dtype=np.int64)
    for sweep in range(100000):
        through = P[:, :, None] + cost; arg = through.argmin(axis=0)
        cand = np.take_along_axis(through, arg[None], 0)[0]
        better = cand < P - 1e-13; np.fill_diagonal(better, False)
        if not better.any(): return None
        P = np.where(better, cand, P)
        pred[hb[better]] = (arg * n + np.arange(n)[:, None])[better]
        mark = {}
        for start in np.nonzero(better.ravel())[0]:
            u = int(start); chain = []
            while u >= 0 and u not in mark:
                mark[u] = start; chain.append(u); u = int(pred[u])
            if u >= 0 and mark[u] == start:
                i = chain.index(u); cyc = chain[i:][::-1]
                return [c % n for c in cyc]
stack = [frozenset()]; nodes = 0; closed = 0; t0 = time.time(); maxdepth = 0
while stack:
    F = stack.pop(); nodes += 1; maxdepth = max(maxdepth, len(F))
    w = negative_walk(F)
    if w is None:
        closed += 1
    else:
        k = len(w)
        if len(set(w)) == k:
            print("better simple cycle:", w, f"{linear_ratio(w, D, hop) * KMS:.10f}", flush=True)
            set_rho(w); stack.append(F)
        else:
            first = {}
            choice = None
            arcs = {(w[i - 1], w[i]) for i in range(k)}
            for (u, v) in arcs:
                if (v, u) in arcs:
                    choice = ((u, v), (v, u)); break
            if choice:
                stack.append(F | {choice[0]}); stack.append(F | {choice[1]}); continue
            for i in range(k):
                x = w[i]; a = w[i - 1]
                if x in first and first[x] != a:
                    choice = ((first[x], x), (a, x)); break
                first.setdefault(x, a)
            assert choice, w
            stack.append(F | {choice[0]}); stack.append(F | {choice[1]})
    if nodes % 200 == 0:
        print(f"nodes {nodes} closed {closed} open {len(stack)} maxdepth {maxdepth} t {time.time()-t0:.0f}s", flush=True)
    if nodes >= int(sys.argv[2]): break
print("incumbent", best, f"{linear_ratio(best, D, hop) * KMS:.10f}")
print(f"DONE nodes {nodes} closed {closed} open {len(stack)} maxdepth {maxdepth}", flush=True)
