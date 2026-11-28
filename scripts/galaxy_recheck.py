#!/usr/bin/env python3
"""Independent recomputation of the moving-galaxy headline numbers.

Shares no code with src/. Written from the definitions in GETCHELL_V2.md:

  star i: position x_i (ly), velocity v_i (c), inertial, catalogue epoch t = 0.
  A forge whose rest frame moves at b commissions trunk i->j with the
  proper-clock offset  c_ij = s_j * b.(x_j-x_i) / (1 - b.v_j),  s_j = sqrt(1-v_j^2),
  and the reverse traversal uses -c_ij (one forge per physical trunk; the
  lower catalogue index owns it).  A closed routed walk returns early iff
  sum(c) + sum(turn times) < 0.

Run:  uv run --with numpy --with scipy scripts/galaxy_recheck.py data/hyg_kinematic_stars.tsv
Output is deterministic (fixed seeds) and is committed as reviews/galaxy-recheck-output.txt.
"""
import itertools
import math
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import NegativeCycleError, bellman_ford

LY_PER_PC = 3.261563777
KMS = 299792.458
AU_PER_LY = 63241.07708426628
HOP = 1382.0 / AU_PER_LY
SHELL = 0.09
ERA = 10600.0 - 2268.0
CAP = 0.74
SEED = 0.90


def load(path, tag):
    names, hips, X, V = [], [], [], []
    for line in open(path):
        if line.startswith("#") or line.startswith("cohort\t") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] != tag:
            continue
        names.append(f[3])
        hips.append(f[2])
        X.append([float(a) * LY_PER_PC for a in f[4:7]])
        V.append([float(a) * LY_PER_PC for a in f[7:10]])
    return names, hips, np.array(X), np.array(V)


def offsets(X, V, rule):
    """c[i,j] for i<j by the named rule, antisymmetric."""
    n = len(X)
    s = np.sqrt(1 - (V**2).sum(1))
    c = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            b = V[i] if rule == "source" else 0.5 * (V[i] + V[j])
            c[i, j] = s[j] * b.dot(X[j] - X[i]) / (1 - b.dot(V[j]))
            c[j, i] = -c[i, j]
    return c


def has_negative_cycle(w):
    """scipy Bellman-Ford from a zero-cost super source."""
    n = len(w)
    rows, cols, vals = [], [], []
    for i in range(n):
        for j in range(n):
            if i != j:
                rows.append(i); cols.append(j); vals.append(w[i, j] if w[i, j] != 0 else 1e-300)
    for j in range(n):
        rows.append(n); cols.append(j); vals.append(1e-300)
    g = csr_matrix((vals, (rows, cols)), shape=(n + 1, n + 1))
    try:
        bellman_ford(g, directed=True, indices=n)
        return False
    except NegativeCycleError:
        return True


def shortest_negative_simple_cycle(w, kmax=5):
    n = len(w)
    for k in range(3, kmax + 1):
        best = (0.0, None)
        for combo in itertools.combinations(range(n), k):
            first = combo[0]
            for perm in itertools.permutations(combo[1:]):
                cyc = (first,) + perm
                tot = sum(w[cyc[a], cyc[(a + 1) % k]] for a in range(k))
                if tot < best[0]:
                    best = (tot, cyc)
        if best[1] is not None:
            return k, best
    return None, (0.0, None)


def router_census(X, V, rule, hop, label):
    n = len(X)
    c = offsets(X, V, rule)
    first = None
    for m in range(3, n + 1):
        if has_negative_cycle(c[:m, :m] + hop * (1 - np.eye(m))):
            first = m
            break
    # triangle census, either orientation
    tri = 0
    worst = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            curl = np.abs(c[i, j] + c[j, j + 1:] - c[i, j + 1:])
            tri += int((curl > 3 * hop).sum())
            if len(curl):
                worst = max(worst, curl.max())
    line = f"  {label}: triangles violating {tri} of {n*(n-1)*(n-2)//6}; max |holonomy| {worst:.5f} yr"
    if first:
        w = c[:first, :first] + hop * (1 - np.eye(first))
        k, (tot, cyc) = shortest_negative_simple_cycle(w)
        radius = np.linalg.norm(X[:first], axis=1).max()
        prev_safe = not has_negative_cycle(c[:first - 1, :first - 1] + hop * (1 - np.eye(first - 1)))
        line += (f"\n    first closed timelike walk at m = {first} relays (radius {radius:.2f} ly), "
                 f"prefix {first-1} safe: {prev_safe}; shortest violating simple cycle has {k} links "
                 f"{cyc} returning {tot:+.6f} yr")
    print(line)
    return c


def golden_ports(X, V, radius):
    """P[h, peer] = catalogue position at t=0 of the port at host h facing peer."""
    n = len(X)
    deg = n - 1
    s = np.sqrt(1 - (V**2).sum(1))
    P = np.zeros((n, n, 3))
    for h in range(n):
        for peer in range(n):
            if peer == h:
                continue
            slot = peer - 1 if peer > h else peer
            z = 1 - 2 * (slot + 0.5) / deg
            phi = slot * math.pi * (3 - math.sqrt(5))
            r = math.sqrt(1 - z * z)
            off = radius * np.array([r * math.cos(phi), r * math.sin(phi), z])
            off = off - V[h] * off.dot(V[h]) / (1 + s[h])  # length contraction along v
            P[h, peer] = X[h] + off
    return P


def turn_times(P, V):
    """T[a,h,b]: proper time at host h for light between its ports facing a and b."""
    n = len(P)
    s = np.sqrt(1 - (V**2).sum(1))
    T = np.full((n, n, n), np.inf)
    for h in range(n):
        gv = V[h] / s[h]
        d = P[h][None, :, :] - P[h][:, None, :]  # [a,b] = P[h,b]-P[h,a]
        odd = d @ gv
        T[:, h, :] = np.sqrt((d**2).sum(-1) + odd**2) + odd
        T[h, h, :] = np.inf
        T[:, h, h] = np.inf
        idx = np.arange(n)
        T[idx, h, idx] = np.inf
    return T


def port_offsets(P, V, rule):
    n = len(P)
    s = np.sqrt(1 - (V**2).sum(1))
    c = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            b = V[i] if rule == "source" else (0.5 * (V[i] + V[j]) if rule == "pair" else np.zeros(3))
            c[i, j] = s[j] * b.dot(P[j, i] - P[i, j]) / (1 - b.dot(V[j]))
            c[j, i] = -c[i, j]
    return c


def walk_fixed_point(edge_cost, T, max_sweeps=200000):
    """Potentials on arrival states (a,h) of the non-backtracking walk graph.

    The step (a,h) -> (h,b), b != a,h, costs T[a,h,b] + edge_cost[h,b].
    Returns (True, sweeps) when Bellman-Ford reaches a fixed point: the potentials
    then certify that no reduced closed walk of any length has negative total.
    Returns (False, sweeps) when the predecessor graph contains a cycle, which
    happens only if a negative closed walk exists.
    """
    n = len(edge_cost)
    D = np.zeros((n, n))
    pred = np.full(n * n, -1, dtype=np.int64)
    jumps = int(math.ceil(math.log2(n * n))) + 2
    hb = np.arange(n * n).reshape(n, n)
    for sweep in range(max_sweeps):
        through = D[:, :, None] + T                      # [a,h,b]
        arg = through.argmin(axis=0)                     # best a for (h,b)
        cand = np.take_along_axis(through, arg[None], 0)[0] + edge_cost
        better = cand < D
        np.fill_diagonal(better, False)
        if not better.any():
            return True, sweep
        D = np.where(better, cand, D)
        pred[hb[better]] = (arg * n + np.arange(n)[:, None])[better]   # state (a,h)
        if sweep % 8 == 7:
            q = pred.copy()
            for _ in range(jumps):
                ok = q >= 0
                q[ok] = q[q[ok]]
            if (q >= 0).any():
                return False, sweep
    return None, max_sweeps


def shell_prefix(P, V, T, rule, label):
    n = len(P)
    c = port_offsets(P, V, rule)
    first = None
    for m in range(3, n + 1):
        ok, _ = walk_fixed_point(c[:m, :m], T[:m, :m, :m])
        if ok is False:
            first = m
            break
        if ok is None:
            raise RuntimeError("undecided prefix")
    # triangle census with physical turns, either orientation
    tri = 0
    for i in range(n):
        for j in range(i + 1, n):
            k = np.arange(j + 1, n)
            if not len(k):
                continue
            fwd = c[i, j] + c[j, k] + c[k, i] + T[k, i, j] + T[i, j, k] + T[j, k, i]
            rev = c[i, k] + c[k, j] + c[j, i] + T[j, i, k] + T[i, k, j] + T[k, j, i]
            tri += int(((fwd < 0) | (rev < 0)).sum())
    # shortest violating simple cycle in the first failing prefix
    desc = ""
    if first:
        for klen in (3, 4):
            best = (0.0, None)
            for combo in itertools.combinations(range(first), klen):
                for perm in itertools.permutations(combo[1:]):
                    cyc = (combo[0],) + perm
                    tot = sum(c[cyc[a], cyc[(a + 1) % klen]] + T[cyc[a - 1], cyc[a], cyc[(a + 1) % klen]]
                              for a in range(klen))
                    if tot < best[0]:
                        best = (tot, cyc)
            if best[1]:
                desc = f"; shortest violating simple cycle {klen} links {best[1]} returning {best[0]:+.6f} yr"
                break
    print(f"  {label}: first closed timelike walk at m = {first} relays "
          f"{desc}; triangles violating {tri}")


def support(Dvec, v, e):
    """max over |delta|<=e of -delta.D/(1-delta.v): the root of q = e |D - q v|."""
    q = e * np.linalg.norm(Dvec)
    for _ in range(60):
        q = e * np.linalg.norm(Dvec - q * v)
    return q


def calibration(X, V, P, T, label, reported):
    """Epoch-zero heliocentric commissioning with bounded frame errors.

    D[i,j] = s_j (end_j - end_i) for i<j ; traversal j->i uses -D ; the velocity in the
    denominator is always that of the higher index (the commissioning destination).
    """
    n = len(X)
    s = np.sqrt(1 - (V**2).sum(1))
    D = np.zeros((n, n, 3))
    for i in range(n):
        for j in range(i + 1, n):
            sep = (P[j, i] - P[i, j]) if P is not None else (X[j] - X[i])
            D[i, j] = s[j] * sep
            D[j, i] = -D[i, j]
    L = np.linalg.norm(D, axis=2)
    if T is None:
        T = np.full((n, n, n), HOP)
        idx = np.arange(n)
        T[idx, idx, :] = np.inf; T[:, idx, idx] = np.inf; T[idx, :, idx] = np.inf
    print(f"  [{label}]")

    # ---- shared forge, triangles only (owner = lowest index of each trunk)
    best = (np.inf, None)
    for i in range(n):
        for j in range(i + 1, n):
            k = np.arange(j + 1, n)
            if not len(k):
                continue
            loss = np.linalg.norm(D[i, j] - D[i, k], axis=1) + L[j, k]
            fwd = T[k, i, j] + T[i, j, k] + T[j, k, i]
            rev = T[j, i, k] + T[i, k, j] + T[k, j, i]
            # first order, orientation with the smaller turn sum fails first
            ratio = np.minimum(fwd, rev) / loss
            a = ratio.argmin()
            if ratio[a] < best[0]:
                best = (ratio[a], (i, j, int(k[a])))
    print(f"    shared-forge triangle limit (first order): {best[0]*KMS:.6f} km/s on {best[1]}")

    # ---- independent per-trunk errors: best 4-cycle by brute force (first order), then exact
    far = np.argsort(-np.linalg.norm(X, axis=1))[:40]
    cand = []
    for quad in itertools.combinations(sorted(far), 4):
        a = quad[0]
        for p, q, r in ((quad[1], quad[2], quad[3]), (quad[1], quad[3], quad[2]), (quad[2], quad[1], quad[3])):
            for cyc in ((a, p, q, r), (a, r, q, p)):
                turns = sum(T[cyc[x - 1], cyc[x], cyc[(x + 1) % 4]] for x in range(4))
                per = sum(L[cyc[x], cyc[(x + 1) % 4]] for x in range(4))
                cand.append((turns / per, cyc))
    cand.sort()
    tri_best = min(
        (min(T[k, i, j] + T[i, j, k] + T[j, k, i], T[j, i, k] + T[i, k, j] + T[k, j, i]) / (L[i, j] + L[j, k] + L[i, k]), (i, j, k))
        for i, j, k in itertools.combinations(sorted(far), 3))

    def exact_threshold(cyc):
        k = len(cyc)
        turns = sum(T[cyc[x - 1], cyc[x], cyc[(x + 1) % k]] for x in range(k))
        lo, hi = 0.0, 1e-3
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            loss = sum(support(D[cyc[x], cyc[(x + 1) % k]], V[max(cyc[x], cyc[(x + 1) % k])], mid) for x in range(k))
            if loss > turns:
                hi = mid
            else:
                lo = mid
        return hi

    e4, cyc4 = min((exact_threshold(c), c) for _, c in cand[:20])
    print(f"    independent per-trunk: best 4-link circuit {tuple(int(x) for x in cyc4)} fails at {e4*KMS:.8f} km/s "
          f"(best triangle, first order: {tri_best[0]*KMS:.6f} km/s)")
    # certificate for every reduced closed walk of every length, slightly below e4
    def cert(e):
        q = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                if i != j:
                    q[i, j] = support(D[i, j], V[max(i, j)], e)
        return walk_fixed_point(-q, T)
    e_safe = e4 * (1 - 1e-7)
    ok, sweeps = cert(e_safe)
    print(f"    potentials on all {n*(n-1)} arrival states exist at {e_safe*KMS:.8f} km/s: {ok} "
          f"({sweeps} sweeps) => no reduced closed walk of any length fails below that")
    ok2, sweeps2 = cert(e4 * (1 + 1e-7))
    print(f"    and at {e4*(1+1e-7)*KMS:.8f} km/s potentials diverge: {ok2 is False} ({sweeps2} sweeps)")

    # ---- shared forge, every length
    vmax = np.linalg.norm(V, axis=1).max()
    canc = np.zeros((n, n, n))
    for h in range(n):
        m = np.arange(n) > h
        tot = np.linalg.norm(D[:, h][:, None, :] + D[h][None, :, :], axis=2)
        cc = L[:, h][:, None] + L[h][None, :] - tot
        mask = m[:, None] & m[None, :]
        canc[:, h, :] = np.where(mask, cc, 0.0)

    def shared_cert(e):
        return walk_fixed_point(-e * L / (1 - e * vmax), T + e * canc)

    lo, hi = e4, 2 * e4
    assert shared_cert(lo)[0] is True and shared_cert(hi)[0] is False
    for _ in range(34):
        mid = 0.5 * (lo + hi)
        r = shared_cert(mid)[0]
        if r is True:
            lo = mid
        elif r is False:
            hi = mid
        else:
            break
    print(f"    shared-forge lower bound valid for every length (turn-pairing relaxation): {lo*KMS:.8f} km/s")

    def shared_threshold(cyc):
        """Exact failure threshold of one closed walk with one error vector per owner,
        each owner pushing against the sum of the chords it owns (first-order optimal direction)."""
        k = len(cyc)
        turns = sum(T[cyc[x - 1], cyc[x], cyc[(x + 1) % k]] for x in range(k))
        own = {}
        for x in range(k):
            h, b = cyc[x], cyc[(x + 1) % k]
            own.setdefault(min(h, b), []).append((h, b))
        S = {o: sum(D[h, b] for h, b in es) for o, es in own.items()}
        lin = sum(np.linalg.norm(v) for v in S.values())
        if lin == 0:
            return np.inf, np.inf
        def margin(e):
            tot = turns
            for o, es in own.items():
                nrm = np.linalg.norm(S[o])
                if nrm == 0:
                    continue
                delta = -e * S[o] / nrm
                for h, b in es:
                    tot += delta.dot(D[h, b]) / (1 - delta.dot(V[max(h, b)]))
            return tot
        lo_, hi_ = 0.0, 4 * turns / lin
        for _ in range(80):
            mid = 0.5 * (lo_ + hi_)
            if margin(mid) < 0:
                hi_ = mid
            else:
                lo_ = mid
        return hi_, turns / lin

    def linear_ratio(cyc):
        k = len(cyc)
        turns = sum(T[cyc[x - 1], cyc[x], cyc[(x + 1) % k]] for x in range(k))
        S = {}
        for x in range(k):
            h, b = cyc[x], cyc[(x + 1) % k]
            S[min(h, b)] = S.get(min(h, b), 0) + D[h, b]
        return turns / sum(np.linalg.norm(v) for v in S.values())

    # randomized local search over simple cycles (insert / delete / replace / reverse / swap).
    # It is a heuristic: on the constant router it stops at a nine-link circuit, while the
    # engine's pair-insertion move reaches an eleven-link circuit that fails earlier.
    rng = np.random.default_rng(20261128)
    pool = [int(x) for x in np.argsort(-np.linalg.norm(X, axis=1))[:45]]
    best_cyc, best_val = None, np.inf
    for restart in range(120):
        k = int(rng.integers(3, 12))
        cyc = [int(x) for x in rng.choice(pool, size=k, replace=False)]
        val = linear_ratio(cyc)
        improved = True
        while improved:
            improved = False
            moves = []
            for i in range(len(cyc)):
                if len(cyc) > 3:
                    moves.append(cyc[:i] + cyc[i + 1:])
                for h in pool:
                    if h in cyc:
                        continue
                    moves.append(cyc[:i] + [h] + cyc[i + 1:])
                    moves.append(cyc[:i] + [h] + cyc[i:])
                for j in range(i + 1, len(cyc)):
                    moves.append(cyc[:i] + cyc[i:j + 1][::-1] + cyc[j + 1:])
                    sw = list(cyc); sw[i], sw[j] = sw[j], sw[i]
                    moves.append(sw)
            for mv in moves:
                v2 = linear_ratio(mv)
                if v2 < val * (1 - 1e-12):
                    cyc, val, improved = mv, v2, True
        if val < best_val:
            best_cyc, best_val = cyc, val
    ex, lin = shared_threshold(best_cyc)
    print(f"    shared-forge best failing circuit found by 120 random-restart local searches: "
          f"{len(best_cyc)} links {best_cyc}, fails at {ex*KMS:.8f} km/s (first order {lin*KMS:.8f})")
    ex_r, lin_r = shared_threshold(list(reported))
    print(f"    circuit reported by the Rust engine {list(reported)}: fails at {ex_r*KMS:.8f} km/s "
          f"(first order {lin_r*KMS:.8f})")
    return best_cyc


def schedule(names, hips, X, V):
    n = len(X)
    vega = X[names.index("Vega")]
    P0 = golden_ports(X, V, SHELL)
    # port positions on the commissioning slice t = ERA, relative to the seed origin
    E = P0 + (V * ERA)[:, None, :] - vega
    res = []
    for u in range(n):
        for v in range(u + 1, n):
            A, B = E[u, v], E[v, u]
            res.append((u, v, A, B, np.linalg.norm(B - A)))

    def need(F, A, B):
        rem = ERA - np.linalg.norm(F) / SEED
        if rem <= 0:
            return 1e9
        return max(np.linalg.norm(F - A), np.linalg.norm(F - B)) / rem

    # lower bound for every link (prepositioned midpoint), upper bound from the midpoint forge
    lower = np.array([0.5 * r[4] / ERA for r in res])
    upper = np.array([need(0.5 * (r[2] + r[3]), r[2], r[3]) for r in res])
    print(f"  chords: min {min(r[4] for r in res):.6f} ly, max {max(r[4] for r in res):.6f} ly "
          f"({hips[res[int(np.argmax([r[4] for r in res]))][0]]}-{hips[res[int(np.argmax([r[4] for r in res]))][1]]})")
    print(f"  prepositioned-midpoint speed: {lower.min():.8f}c .. {lower.max():.8f}c")
    # optimise the forge site in 3D for every link whose midpoint bound could exceed the current best
    best = np.zeros(len(res))
    order = np.argsort(-upper)
    peak = 0.0
    done = 0
    for idx in order:
        if upper[idx] < peak:
            break  # its optimum is below the midpoint value, which is already below the peak
        u, v, A, B, d = res[idx]
        x0 = 0.5 * (A + B)
        r = minimize(lambda F: need(F, A, B), x0, method="Nelder-Mead",
                     options={"xatol": 1e-9, "fatol": 1e-13, "maxiter": 20000, "maxfev": 20000})
        r = minimize(lambda F: need(F, A, B), r.x, method="Powell", options={"xtol": 1e-10, "ftol": 1e-14})
        best[idx] = min(r.fun, upper[idx])
        if best[idx] > peak:
            peak, who, where = best[idx], (u, v), r.x
        done += 1
    print(f"  peak required cruise speed with a 0.90c seed from Vega: {peak:.8f}c on "
          f"HIP {hips[who[0]]}-HIP {hips[who[1]]} (optimised {done} candidate links; "
          f"forge {np.round(where,3)} ly from Vega, launch yr {np.linalg.norm(where)/SEED:.3f}); "
          f"headroom under {CAP}c: {CAP-peak:.8f}")
    print(f"  links whose midpoint-forge speed already fits the cap: {(upper <= CAP).sum()} of {len(res)}; "
          f"all {len(res)} fit after optimising: {bool(peak <= CAP)}")
    # forge sites on the chord
    off = 0
    fr = np.linspace(0, 1, 20001)
    for u, v, A, B, d in res:
        F = A[None, :] + fr[:, None] * (B - A)[None, :]
        ok = np.linalg.norm(F, axis=1) / SEED <= ERA - np.maximum(fr, 1 - fr) * d / CAP
        off += int(not ok.any())
    print(f"  links with no feasible forge site anywhere on their chord: {off}")
    # forge from Vega itself
    direct = sum(max(np.linalg.norm(A), np.linalg.norm(B)) / ERA <= CAP for _, _, A, B, _ in res)
    print(f"  links deliverable from a forge at Vega itself: {direct}")

    # deployment-freedom volumes: {(F,t): |F|<=0.9t, |F-A|,|F-B| <= 0.74(T-t), 0<=t<=T}
    def pre4(d):
        reach = 2 * CAP * ERA
        ex = max(reach - d, 0.0)
        return math.pi * ex**3 * (reach + d) / (48 * CAP)

    def seeded_mc(A, B, N=40_000_000, seed=1):
        rng = np.random.default_rng(seed)
        d = np.linalg.norm(B - A)
        tmax = ERA - d / (2 * CAP)
        mid = 0.5 * (A + B)
        ax = (B - A) / d
        # bounding cylinder of the t=0 lens, which contains every later lens
        r0 = CAP * ERA
        hz = r0 - d / 2
        rho = math.sqrt(max(r0 * r0 - d * d / 4, 0.0))
        # orthonormal frame
        tmp = np.array([1.0, 0, 0]) if abs(ax[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = np.cross(ax, tmp); e1 /= np.linalg.norm(e1)
        e2 = np.cross(ax, e1)
        hits = 0
        done = 0
        while done < N:
            m = min(1_000_000, N - done)
            t = rng.uniform(0, tmax, m)
            z = rng.uniform(-hz, hz, m)
            rr = rho * np.sqrt(rng.uniform(0, 1, m))
            th = rng.uniform(0, 2 * math.pi, m)
            F = mid + z[:, None] * ax + (rr * np.cos(th))[:, None] * e1 + (rr * np.sin(th))[:, None] * e2
            R = CAP * (ERA - t)
            ok = (np.linalg.norm(F - A, axis=1) <= R) & (np.linalg.norm(F - B, axis=1) <= R) \
                & (np.linalg.norm(F, axis=1) <= SEED * t)
            hits += int(ok.sum())
            done += m
        box = tmax * 2 * hz * math.pi * rho * rho
        p = hits / N
        return box * p, box * math.sqrt(p * (1 - p) / N)

    ds = np.array([r[4] for r in res])
    print(f"  prepositioned 4D volume (closed form pi E^3 (R+D)/(48 beta)): "
          f"{min(pre4(d) for d in ds):.6e} .. {max(pre4(d) for d in ds):.6e} ly^3 yr")
    for lab, idx in (("longest chord", int(ds.argmax())), ("shortest chord", int(ds.argmin())), ("speed-limiting link", [i for i, r in enumerate(res) if (r[0], r[1]) == who][0])):
        u, v, A, B, d = res[idx]
        vol, err = seeded_mc(A, B)
        print(f"  seeded 4D volume, {lab} HIP {hips[u]}-HIP {hips[v]} (chord {d:.3f} ly): "
              f"Monte Carlo {vol:.4e} +- {err:.1e} ly^3 yr")
    # port spacing sets the operating allowance
    sp = np.inf
    for h in range(n):
        d = np.linalg.norm(P0[h][:, None, :] - P0[h][None, :, :], axis=2)
        d[h, :] = np.inf; d[:, h] = np.inf
        np.fill_diagonal(d, np.inf)
        sp = min(sp, d.min())
    print(f"  closest two ports on one shell: {sp:.8f} ly = {sp*AU_PER_LY:.2f} AU")


def main():
    path = sys.argv[1]
    names, hips, X, V = load(path, "B")
    n = len(X)
    print(f"cohort B: {n} stars, outermost {np.linalg.norm(X,axis=1).max():.2f} ly, "
          f"fastest {np.linalg.norm(V,axis=1).max()*KMS:.2f} km/s, hop {HOP:.9f} yr")
    print("== fixed-latency routers, every forge zeroes in its own frame, epoch 0 ==")
    router_census(X, V, "source", HOP, "source-star rest, 1,382 AU/c")
    router_census(X, V, "pair", HOP, "pair-mean velocity, 1,382 AU/c")
    router_census(X, V, "source", SHELL, "source-star rest, 0.09 yr")
    router_census(X, V, "pair", SHELL, "pair-mean velocity, 0.09 yr")
    print("== physical 125-port golden-spiral shells of radius 0.09 ly ==")
    P = golden_ports(X, V, SHELL)
    T = turn_times(P, V)
    shell_prefix(P, V, T, "source", "source-star rest")
    shell_prefix(P, V, T, "pair", "pair-mean velocity")
    print("== calibration tolerance about the heliocentric epoch-0 leaf ==")
    calibration(X, V, None, None, "1,382 AU/c router", [125, 124, 123, 122, 121, 120, 113, 114, 115, 116, 118])
    calibration(X, V, P, T, "0.09 ly shells", [121, 118, 112, 109, 120, 123, 124, 125, 122])
    print("== deployment to the moving ports at T = 8,332 yr ==")
    schedule(names, hips, X, V)


if __name__ == "__main__":
    main()
