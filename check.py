"""Deterministic finite tests for the reference note. Requires Python 3.10+ and NumPy.
Run without -O. The tests neither certify an asymptotic claim nor score answers.
"""
import itertools
import json
import math
import sys
import time

import numpy as np


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def signs(n):
    return np.array(list(itertools.product((-1.0, 1.0), repeat=n)))


def rank_test():
    # A diagonal probability matrix on two alphabets. Compute its rank and
    # weighted operator norm without forming an n by n matrix.
    n, eps = 2048, 0.1
    p = np.full(n, (1 - 2e-6) / (n - 2))
    p[:2] = 1e-6
    eta = p @ p  # G is the equality event
    k = 8 * (1 + 2 * eps) / (1 - eps)
    bound = (1 - eps)**4 / (256 * (1 + 2 * eps)**2 * eta)
    for trace_one in (False, True):
        z = p.astype(complex)
        z[0] += .04j
        z[1] += -.04j if trace_one else .04
        z[2] += .001j
        z[3] -= .001j
        err = np.abs(z - p).sum()
        if trace_one:
            require(abs(z.sum() - 1) < 1e-12 and err <= 2 * eps, "trace convention")
        else:
            require(err <= eps, "raw error")
        keep = np.abs(z) <= k * p
        require(keep.sum() == n - 2, "heavy rows")
        require(abs(z[keep].sum()) >= (1 - eps) / 2, "retained event")
        require(np.max(np.abs(z[keep]) / p[keep]) <= k, "weighted norm")
        require(1 < bound <= np.count_nonzero(z), "rank bound")
    # A genuinely nondiagonal matrix of complex grouped weights.
    p = np.full(32, 1 / 32)
    joint = np.diag(p)
    z = joint + .04j * (np.roll(joint, 1, axis=0) - np.roll(joint, 2, axis=0))
    u = z / np.sqrt(np.outer(p, p))
    require(np.abs(z - joint).sum() <= eps, "complex perturbation")
    require(np.linalg.norm(u, 2) <= k, "weighted norm with off-diagonal entries")
    require(abs(np.trace(z)) <= np.linalg.norm(u, "fro") * np.sqrt(p @ p) + 1e-12,
            "event Cauchy-Schwarz")
    return {"cases": 3, "diagonal_size": n, "rank_bound_before_rounding": round(bound, 6)}


def cores_and_tilts():
    # Enumerate the free block, then stress-test the proof with symmetric
    # ternary variables at the allowed minimum second moment.
    for m in range(1, 11):
        x = signs(m)
        logw = sum((60 * (x[:, :-r] * x[:, r:]).sum(axis=1) / r**2
                    for r in range(1, m)), np.zeros(len(x)))
        w = np.exp(logw - logw.max())
        require(w @ x.mean(axis=1)**2 / w.sum() >= .99, "free moment")
    cases = 0
    for k in (1, 2, 4, 8):
        q = np.ones((1, 1))
        while len(q) < k:
            q = np.block([[q, q], [q, -q]]) / np.sqrt(2)
        if k <= 4:
            x = np.array(list(itertools.product((-1., 0., 1.), repeat=k)))
            w = np.prod(np.where(x == 0, .01, .495), axis=1)
        else:
            x = signs(k)
            w = np.full(len(x), 1 / len(x))
        f, base = x @ q @ x.T, np.outer(w, w)
        for t in (.10, .15, .199):
            scale = k * t * t
            joint = base * np.exp(t * f)
            logz = np.log(joint.sum())
            require(.48 * scale <= logz <= .5 * scale + 1e-12, "log partition")
            joint /= joint.sum()
            px, py = joint.sum(axis=1), joint.sum(axis=0)
            for marg in (px, py):
                require(np.max(np.log(marg / w)) <= .02 * scale + 1e-12, "density ratio")
            hit = f >= .6 * t * k
            require(joint[~hit].sum() <= np.exp(-.06 * scale), "miss")
            require(np.outer(px, py)[hit].sum() <= np.exp(-.14 * scale), "false hit")
            cases += 1
    return {"free_intervals": 10, "tilts": cases}


def buffers():
    # Divide each retained edge weight by exp(B). Use expm1 even at B=60.
    cases = 0
    worst = 0.
    for b, m in itertools.product((.2, 1.5, 60.), (2, 4, 6, 8)):
        u = math.exp(-2*b)
        logt = (m+1) * (math.log1p(-u) - math.log1p(u))
        for left, right in itertools.product((-1, 1), repeat=2):
            x = signs(m)
            y = np.column_stack((np.full(len(x), left), x, np.full(len(x), right)))
            defects = y[:, 1:] != y[:, :-1]
            counts = defects.sum(axis=1)
            intact = (u**counts).sum()
            cut = (u**(counts - defects[:, m//2])).sum()
            parity = 1 + math.exp(logt) if left == right else -math.expm1(logt)
            exact = .5 * (1+u)**(m+1) * parity
            worst = max(worst, abs(intact/exact - 1), abs(cut/(1+u)**m - 1))
            cases += 1
    require(worst < 1e-12, "buffer transfer")
    return {"endpoint_cases": cases, "relative_tolerance": 1e-12}


def shells():
    cases = 0
    for alpha in (1.05, 1.25, 1.5, 1.9, 2.):
        gamma = 2 * (2 - alpha) / 3
        for s in range(2, 61):
            r = 2**s
            k = 2**math.floor(gamma * (s+2))
            if k > r//4:
                continue
            m = r//(2*k)
            div = (s+1) & -(s+1)
            require(m % 2 == 0 and 2*k*m == r, "geometry")
            require(1/(600*div*m*m*math.sqrt(k)) <= (4*r)**(-alpha), "pair bound")
            for b in (60., 119.99, 120., 240., 719.):
                if 2**math.floor(math.log2(b/60)) == div:
                    require(.1 <= b/(600*div) < .2, "temperature selection")
            cases += 1
    return {"levels": cases}


def purification():
    # Directly reshape an operator across all three paired cuts of four spins.
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    eye = np.eye(2)
    def word(ops):
        out = 1
        for i in range(4):
            out = np.kron(out, ops.get(i, eye))
        return out
    cases = 0
    for alpha, beta in itertools.product((1.5, 2., 2.5), (.04, .5)):
        edges = [(i, j, .3/(j-i)**alpha) for i in range(4) for j in range(i+1, 4)]
        h = sum(c*word({i:z, j:z}) for i, j, c in edges) - .4*sum(word({i:x}) for i in range(4))
        eig, v = np.linalg.eigh(h)
        a = (v*np.exp(-beta*eig/2)) @ v.T
        a /= np.linalg.norm(a)
        for cut in (1, 2, 3):
            weight = sum(c for i, j, c in edges if i < cut <= j)
            l, r = 2**cut, 2**(4-cut)
            mat = a.reshape(l, r, l, r).transpose(0, 2, 1, 3).reshape(l*l, r*r)
            s = np.linalg.svd(mat, compute_uv=False)
            require(abs(s@s - 1) < 1e-12, "normalization")
            require(np.log(s.sum()) <= 17*beta*weight/2 + 1e-12, "Schmidt sum")
            cases += 1
    return {"paired_cuts": cases}


def main():
    start = time.monotonic()
    tests = (rank_test, cores_and_tilts, buffers, shells, purification)
    results = {}
    state = "interrupted or failed"
    try:
        for test in tests:
            if sys.stderr.isatty():
                print(f"\r{test.__name__:22s} {len(results)}/{len(tests)} complete "
                      f"{time.monotonic()-start:.2f}s", end="", file=sys.stderr, flush=True)
            results[test.__name__] = test()
        state = "passed"
        print(json.dumps(results, indent=2))
    finally:
        prefix = "\r" if sys.stderr.isatty() else ""
        print(f"{prefix}Finite checks {state} | {len(results)}/{len(tests)} complete "
              f"| {time.monotonic()-start:.2f}s    ", file=sys.stderr)


if __name__ == "__main__":
    main()
