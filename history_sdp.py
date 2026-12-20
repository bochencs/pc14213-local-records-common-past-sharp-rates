"""Finite disjoint-bank history program from equations (3)-(4).

All data in this implementation are real. Real parts suffice for every
signed additivity discrepancy under these real linear constraints. The
implementation is intended for small examples. It is neither a proof of
the analytic bounds nor an optimizer for complex interference or (17).
"""
from itertools import product, combinations
from collections import defaultdict
import numpy as np
import cvxpy as cp
from scipy.linalg import null_space


def indices(values):
    """Preserve the declared order and collect positions of equal entries."""
    table = defaultdict(list)
    for j, v in enumerate(values):
        table[v].append(j)
    return table


def indicator_groups(values):
    table = indices(values)
    return {k: np.isin(np.arange(len(values)), js).astype(float)
            for k, js in table.items()}


class Program:
    def __init__(self, layers, banks, protected, exact_singles=True):
        """
        layers[t] is a dict {family: number_of_outcomes}.
        banks[j] is (family, upper_bound_on_mean_error), one per copy.
        protected[t] is an iterable of zero-based copy numbers, or
        a dict {copy_number: protected_prefix_length} as in section 6.8.
        Copy labels are tuples of the corresponding family's outcomes.
        Histories are tuples of simultaneous outcome tuples in dict order.
        """
        if not layers or len(layers) != len(protected):
            raise ValueError("Supply one protection set per layer")
        fam = list(dict.fromkeys(i for layer in layers for i in layer))
        if (not fam or any(not layer or min(layer.values()) < 2 for layer in layers)
                or set(fam) != {i for i, _ in banks}
                or any(not (0 <= e <= 1) for _, e in banks)):
            raise ValueError("Each event needs >=2 outcomes and each family a bank")
        protected = [dict(y) if isinstance(y,dict) else {j: None for j in y}
                     for y in protected]
        if any(not (0 <= j < len(banks)) for y in protected for j in y):
            raise ValueError("Unknown copy number")
        for mask in protected:
            for j, depth in mask.items():
                if depth is not None and (not isinstance(depth,int) or
                    not 0 <= depth <= sum(banks[j][0] in layer for layer in layers)):
                    raise ValueError("Impossible protected prefix depth")
        alphabets = [list(product(*(range(n) for n in layer.values())))
                     for layer in layers]
        self.histories = H = list(product(*alphabets))
        self.n = n = len(H)
        def label(h, i):
            return tuple(a[list(layer).index(i)] for a, layer in zip(h, layers)
                         if i in layer)
        D = {i: indicator_groups([label(h, i) for h in H]) for i in fam}
        strings = list(product(*(D[i] for i, _ in banks)))
        # For zero tolerance, a wrong-label indicator must be in the
        # kernel of each corresponding PSD matrix. Parameterize that face.
        self.X = X = {}
        self.blocks = []
        self.constraints = con = []
        for r in strings:
            wrong = [d for j, (i, e) in enumerate(banks) if e == 0
                     for c, d in D[i].items() if c != r[j]]
            U = null_space(np.array(wrong)) if wrong else np.eye(n)
            if U.shape[1] == 0:
                continue
            Z = cp.Variable((U.shape[1], U.shape[1]), symmetric=True)
            self.blocks.append(Z)
            con.append(Z >> 0)
            X[r] = U @ Z @ U.T
        self.G = G = sum(X.values())
        con.append(cp.sum(G) == 1)
        for t, F in enumerate(protected):
            prefix = indicator_groups([h[:t + 1] for h in H])
            groups = defaultdict(list)
            for r, x in X.items():
                groups[tuple(r[j][:F[j]] for j in F)].append(x)
            parents = list(product(*alphabets[:t]))
            child = [np.column_stack([prefix[p+(a,)] for p in parents])
                     for a in alphabets[t]]
            for blocks in groups.values():
                Y = sum(blocks)
                for A, B in combinations(child, 2):
                    con.append(A.T @ Y @ B == 0)
        if exact_singles:
            for i in fam:
                for a, b in combinations(D[i].values(), 2):
                    con.append(a @ G @ b == 0)
        self.errors = []
        for j, (i, e) in enumerate(banks):
            err = sum(d @ x @ d for r, x in X.items()
                      for c, d in D[i].items() if c != r[j])
            if e > 0:
                con.append(err <= e)
            self.errors.append(err)
        self.weight = cp.Parameter((n, n), symmetric=True)
        self.sdp = cp.Problem(cp.Maximize(cp.sum(cp.multiply(self.weight, G))), con)

    def optimize(self, mask, sign=1, solver='CLARABEL'):
        """Largest signed discrepancy for one event. Numerical, not certified."""
        u = np.asarray(mask, dtype=float)
        if (len(u) != self.n or not np.all(np.isin(u, [0, 1]))
                or sign not in (-1, 1)):
            raise ValueError("Need a binary mask and sign +/-1")
        self.weight.value = sign * (np.outer(u, u) - np.diag(u))
        if solver == "CLARABEL":
            val = self.sdp.solve(solver=solver, warm_start=False,
                                 tol_gap_rel=3e-8, tol_gap_abs=3e-8,
                                 tol_feas=3e-8, max_iter=350)
        elif solver == "SCS":
            val = self.sdp.solve(solver=solver, warm_start=False,
                                 eps=1e-8, max_iters=40000)
        else:
            raise ValueError("Expected CLARABEL or SCS")
        if self.sdp.status not in ("optimal", "optimal_inaccurate"):
            raise RuntimeError(self.sdp.status)
        residual = max(float(np.max(c.violation())) for c in self.constraints)
        residual = max(residual, abs(np.trace(self.G.value)-1))
        return float(val), residual, self.sdp.status

    def delta(self, max_histories=8):
        """Exhaustively enumerate masks and signs, skipping singleton zeros."""
        if self.n > max_histories:
            raise ValueError("Exponential enumeration. Raise the limit explicitly.")
        best = (0., (), 1)
        residual = inaccurate = count = 0
        for mask in product(range(2), repeat=self.n):
            if sum(mask) < 2:
                continue
            for sign in (1, -1):
                val, err, status = self.optimize(mask, sign)
                best = max(best, (val, mask, sign))
                residual = max(residual, err)
                count += 1
                inaccurate += int(status != "optimal")
        return best, residual, inaccurate, count

