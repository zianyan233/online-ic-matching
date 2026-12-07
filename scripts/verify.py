#!/usr/bin/env python3
"""Exact verification of favorite-server policies and their weighted mixtures.

Default: standard-library verification, including independent permutation replay.
--generate requires scipy. Set OPENBLAS_NUM_THREADS=1 for both commands.
"""

import argparse
import json
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
from tempfile import TemporaryDirectory

CERTS = Path(__file__).resolve().with_name("certificates.json")
REJECT = -1


def accumulate(row, col, value):
    row[col] = row.get(col, 0) + value
    if not row[col]:
        del row[col]


def dot(row, vector):
    return sum((a * vector[i] for i, a in row.items() if vector[i]), F(0))


class FavoriteLP:
    """Orbit-reduced occupancy measures. Profiles list favorites in decreasing value order."""

    def __init__(self, m, n, required=False, psf=False):
        self.m, self.n, self.required, self.psf = m, n, required, psf
        self.full = (1 << m) - 1
        self.renamings = list(permutations(range(m)))
        self.canonical = lru_cache(None)(self._canonical)
        self.columns = {}
        self.eq, self.ub = [], []
        self.ratio = self.index(("ratio",))
        for t in range(n + 1):
            for profile in product(range(m), repeat=t):
                if profile != self.canonical(profile, 0, REJECT)[0]:
                    continue
                self.build_flow(profile)
                if t == n:
                    self.build_performance(profile)

    def _canonical(self, profile, free, action):
        return min(
            (
                tuple(p[s] for s in profile),
                sum(1 << p[s] for s in range(self.m) if free & (1 << s)),
                REJECT if action == REJECT else p[action],
            )
            for p in self.renamings
        )

    def index(self, key):
        if key not in self.columns:
            self.columns[key] = len(self.columns)
        return self.columns[key]

    def state(self, profile, free):
        return self.index(("q", self.canonical(profile, free, REJECT)))

    def move(self, profile, rank, free, action):
        return self.index(("x", rank, self.canonical(profile, free, action)))

    def masks(self, elapsed):
        for h in range(self.full + 1):
            if self.m - h.bit_count() <= elapsed and (
                not self.required or h.bit_count() <= self.n - elapsed
            ):
                yield h

    def actions(self, free, time):
        for s in range(self.m):
            if free & (1 << s):
                yield s
        if not self.required or free.bit_count() <= self.n - time:
            yield REJECT

    def build_flow(self, profile):
        t = len(profile)
        if t == 0:
            self.eq.append(({self.state((), self.full): 1}, 1))
            return
        inflow = {h: {} for h in self.masks(t)}
        for k in range(t):
            previous = profile[:k] + profile[k + 1 :]
            for h in self.masks(t - 1):
                row = {self.state(previous, h): -1}
                for a in self.actions(h, t):
                    col = self.move(profile, k, h, a)
                    accumulate(row, col, 1)
                    dest = h if a == REJECT else h ^ (1 << a)
                    accumulate(inflow[dest], col, 1)
                self.eq.append((row, 0))
        for h, row in inflow.items():
            accumulate(row, self.state(profile, h), -t)
            self.eq.append((row, 0))

    def build_performance(self, profile):
        n, m = self.n, self.m
        # Multiply position probabilities by n! throughout.
        service = [[{} for _ in range(m if self.psf else 1)] for _ in range(n)]
        gain = [{} for _ in range(n)]
        for t in range(1, n + 1):
            scale = factorial(t - 1) * factorial(n - t)
            for ids in combinations(range(n), t):
                prefix = tuple(profile[i] for i in ids)
                for k, user in enumerate(ids):
                    for h in self.masks(t - 1):
                        for a in self.actions(h, t):
                            if a == REJECT:
                                continue
                            col = self.move(prefix, k, h, a)
                            accumulate(service[t - 1][a if self.psf else 0], col, scale)
                            if a == profile[user]:
                                accumulate(gain[user], col, scale)
        for t in range(1, n):
            for first, now in zip(service[0], service[t]):
                row = first.copy()
                for col, v in now.items():
                    accumulate(row, col, -v)
                self.eq.append((row, 0))
        row = {}
        for k, g in enumerate(gain, 1):
            for col, v in g.items():
                accumulate(row, col, -v)
            row[self.ratio] = factorial(n) * len(set(profile[:k]))
            self.ub.append((row.copy(), 0))

    def solve(self):
        import numpy as np
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix

        def matrix(rows):
            entries = [(i, j, v) for i, (r, _) in enumerate(rows) for j, v in r.items()]
            i, j, v = zip(*entries)
            return coo_matrix((v, (i, j)), shape=(len(rows), len(self.columns))).tocsr()

        objective = np.zeros(len(self.columns))
        objective[self.ratio] = -1
        sol = linprog(
            objective,
            A_eq=matrix(self.eq),
            b_eq=[v for _, v in self.eq],
            A_ub=matrix(self.ub),
            b_ub=[v for _, v in self.ub],
            method="highs-ds",
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        # For max g with Ax<=b and Ex=d the UB multiplier is nonnegative.
        for cap in (10000, 1000000, 10000000, 100000000):
            vectors = [sol.x, -sol.eqlin.marginals, -sol.ineqlin.marginals]
            exact = [
                [F(float(x)).limit_denominator(cap) for x in vec] for vec in vectors
            ]
            try:
                self.check(*exact)
                return exact
            except ArithmeticError:
                pass
        raise ArithmeticError(
            f"could not certify the floating basis for {self.m, self.n}"
        )

    def check(self, x, y, z):
        def require(test, msg):
            if not test:
                raise ArithmeticError(msg)

        require(
            list(map(len, (x, y, z)))
            == [len(self.columns), len(self.eq), len(self.ub)],
            "dimensions",
        )
        require(min(x) >= 0 and min(z) >= 0, "nonnegativity")
        require(all(dot(r, x) == b for r, b in self.eq), "primal equality")
        require(all(dot(r, x) <= b for r, b in self.ub), "primal inequality")
        reduced = [F(0)] * len(x)
        cost = F(0)
        for rows, multipliers in ((self.eq, y), (self.ub, z)):
            for (row, rhs), v in zip(rows, multipliers):
                if v:
                    cost += v * rhs
                    for i, a in row.items():
                        reduced[i] += a * v
        reduced[self.ratio] -= 1
        require(min(reduced) >= 0, "dual column inequality")
        require(cost == x[self.ratio], "primal-dual gap")

    def enumerate_profile(self, profile, x):
        """Apply each transition to actual path mass on all n! arrival orders."""
        n, m = self.n, self.m
        service = [[F(0)] * m for _ in range(n)]
        allocation = [[F(0)] * m for _ in range(n)]
        orders_checked = 0
        for order in permutations(range(n)):
            mass = {self.full: F(1)}
            for t, user in enumerate(order, 1):
                ids = sorted(order[:t])
                prefix = tuple(profile[i] for i in ids)
                k = ids.index(user)
                previous = prefix[:k] + prefix[k + 1 :]
                next_mass = defaultdict(F)
                for h, prob in mass.items():
                    denom = x[self.state(previous, h)]
                    if denom <= 0:
                        raise ArithmeticError(
                            "positive-probability state with empty LP mass"
                        )
                    for a in self.actions(h, t):
                        joint = x[self.move(prefix, k, h, a)]
                        if not joint:
                            continue
                        p = prob * joint / denom
                        dest = h
                        if a != REJECT:
                            dest ^= 1 << a
                            service[t - 1][a] += p
                            allocation[user][a] += p
                        next_mass[dest] += p
                if sum(next_mass.values()) != 1:
                    raise ArithmeticError("kernel normalization")
                mass = next_mass
            if self.required and set(mass) != {0}:
                raise ArithmeticError("server left unused")
            orders_checked += 1
        return service, allocation, orders_checked  # both matrices scaled by n!

    def replay(self, x):
        n, m = self.n, self.m
        profiles_checked = 0
        orders_checked = 0
        for profile in product(range(m), repeat=n):
            service, allocation, orders = self.enumerate_profile(profile, x)
            if orders != factorial(n):
                raise ArithmeticError("arrival order coverage")
            gain = [row[s] for row, s in zip(allocation, profile)]
            if len(set(map(sum, service))) != 1 or (
                self.psf and any(v != service[0] for v in service)
            ):
                raise ArithmeticError("fairness replay")
            for k in range(1, n + 1):
                if sum(gain[:k]) < factorial(n) * len(set(profile[:k])) * x[self.ratio]:
                    raise ArithmeticError("threshold reward replay")
            profiles_checked += 1
            orders_checked += orders
        return profiles_checked, orders_checked


def pack(vector):
    return {str(i): str(v) for i, v in enumerate(vector) if v}


def unpack(data, length):
    values = [F(0)] * length
    for key, value in data.items():
        i = int(key)
        if not 0 <= i < length:
            raise ValueError("certificate index out of range")
        values[i] = F(value)
    return values


def baseline(n, required):
    # Exhaust all breakpoints of rho, including the ends of its feasible interval.
    candidates = {F(0), F(1, n)}
    if not required:
        candidates.update(F(1, 2 * t - 1) for t in range(1, n + 1) if 2 * t - 1 >= n)

    def rho(p):
        return sum(min(t * p, 1 - (t - 1) * p) for t in range(1, n + 1)) / n

    return max((rho(p), p) for p in candidates)


def lift(n, required, a):
    b, p = baseline(n, required)
    beta = p / n * (2 if p == F(1, n) and n >= 2 else 1)
    alpha = beta / (a + beta) if a > b else F(0)
    return b, alpha, (1 - alpha) * b + alpha * a


def transport(weights, users, servers):
    """Exact conditional LP value: row supply t, user demand h, objective divided by t*h."""
    t, h = len(users), len(servers)

    @lru_cache(None)
    def fill(i, remaining):
        if i == h:
            return F(0)
        s = servers[i]
        best = None
        for shipments in product(*(range(min(t, r) + 1) for r in remaining)):
            if sum(shipments) != t:
                continue
            reward = sum(amount * weights[v][s] for amount, v in zip(shipments, users))
            rest = tuple(r - a for r, a in zip(remaining, shipments))
            value = reward + fill(i + 1, rest)
            if best is None or value > best:
                best = value
        if best is None:
            raise ArithmeticError("infeasible transportation state")
        return best

    return fill(0, (h,) * t) / (t * h)


def weighted_example(weights, required, bundle):
    """Evaluate the actual mixed policy, including earnings on nonfavorite assignments."""
    if not weights or not weights[0]:
        raise ValueError("expected at least one user and one server")
    n, m = len(weights), len(weights[0])
    if not all(len(w) == m and min(w) >= 0 for w in weights):
        raise ValueError("expected a rectangular matrix of nonnegative weights")
    name = f"{m},{n},{int(required)},0"
    if name not in bundle:
        raise ValueError("market/use combination outside the certificate bundle")
    if m > n:
        # Only (3,2) in the grid. The PSF lower-bound mechanism uses one uniform slot.
        reward = sum(max(row) for row in weights) / n
        return reward, [
            [
                F(sum(row.index(max(row)) == s for row in weights), n * n)
                for s in range(m)
            ]
            for _ in range(n)
        ]
    lp = FavoriteLP(m, n, required)
    x = unpack(bundle[name][0], len(lp.columns))
    _, alpha, _ = lift(n, required, x[lp.ratio])
    ranked = sorted(
        weights, key=max, reverse=True
    )  # stable input row index breaks ties
    favorites = tuple(row.index(max(row)) for row in ranked)
    service, assignment, _ = lp.enumerate_profile(favorites, x)
    favorite_reward = sum(
        v * w for row, wrow in zip(assignment, ranked) for v, w in zip(row, wrow)
    ) / factorial(n)
    _, p = baseline(n, required)
    D = p.denominator  # selected maximizer is always the reciprocal of an integer
    if p != F(1, D):
        raise ArithmeticError("expected integer dummy-server parameter")
    padded = [tuple(row) + (F(0),) * (D - m) for row in ranked]
    base_reward = F(0)
    for t in range(1, n + 1):
        h = D - t + 1
        total = sum(
            transport(padded, users, servers)
            for users in combinations(range(n), t)
            for servers in combinations(range(D), h)
        )
        base_reward += total / (comb(n, t) * comb(D, h))
    reward = alpha * favorite_reward + (1 - alpha) * base_reward
    marginals = [
        [alpha * v / factorial(n) + (1 - alpha) * p for v in row] for row in service
    ]
    return reward, marginals


def show_example(weights, required, bundle):
    weights = [tuple(map(F, row)) for row in weights]
    reward, marginals = weighted_example(weights, required, bundle)
    n, m = len(weights), len(weights[0])
    # Nonnegative weights on a complete graph allow a maximum matching of size min(m,n).
    k = min(m, n)
    opt = max(
        sum(weights[v][s] for v, s in zip(users, servers))
        for users in combinations(range(n), k)
        for servers in permutations(range(m), k)
    )
    print(
        "Expected reward",
        reward,
        "offline optimum",
        opt,
        "ratio",
        reward / opt if opt else "vacuous",
    )
    for t, row in enumerate(marginals, 1):
        print(
            "Position",
            t,
            "per-server probabilities",
            *(str(v) for v in row),
            "total",
            sum(row),
        )
    if len(set(map(sum, marginals))) != 1:
        raise ArithmeticError("mixed policy IC")
    return marginals


def incomplete_check(n):
    # max c over (q,c)>=0, n*q<=1, c-q<=0. Verify both sides.
    upper = [({0: n}, 1), ({0: -1, 1: 1}, 0)]
    primal = [F(1, n), F(1, n)]
    dual = [F(1, n), F(1)]
    if (
        min(primal + dual) < 0
        or any(dot(row, primal) > rhs for row, rhs in upper)
        or any(
            sum(dual[i] * row.get(j, 0) for i, (row, _) in enumerate(upper)) < objective
            for j, objective in enumerate((0, 1))
        )
        or sum(v * b for v, (_, b) in zip(dual, upper)) != primal[1]
    ):
        raise ArithmeticError("incomplete-market certificate")
    return primal[1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    parser.add_argument(
        "--matrix",
        help="JSON matrix with one row per user; entries can be fraction strings",
    )
    parser.add_argument(
        "--required", action="store_true", help="use every server in --matrix mode"
    )
    args = parser.parse_args()
    if args.matrix:
        show_example(
            json.loads(args.matrix, parse_float=Decimal),
            args.required,
            json.loads(CERTS.read_text()),
        )
        raise SystemExit

    markets = [(2, 2), (3, 2), (2, 3), (3, 3), (2, 4), (3, 4), (4, 4)]
    bundle = {} if args.generate else json.loads(CERTS.read_text())
    print(
        "m n use fairness   favorite LP optimum | full-weight PSF | favorite mix | full-weight IC lower bound | labeled profiles replayed"
    )
    checked_keys = set()
    profile_count = 0
    order_count = 0
    for m, n in markets:
        for required in [False, True] if m <= n else [False]:
            for psf in (False, True):
                lp = FavoriteLP(m, n, required, psf)
                name = f"{m},{n},{int(required)},{int(psf)}"
                if args.generate:
                    exact = lp.solve()
                    bundle[name] = list(map(pack, exact))
                else:
                    exact = [
                        unpack(d, l)
                        for d, l in zip(
                            bundle[name],
                            (len(lp.columns), len(lp.eq), len(lp.ub)),
                            strict=True,
                        )
                    ]
                lp.check(*exact)
                x = exact[0]
                a = x[lp.ratio]
                checked, orders = lp.replay(x)
                checked_keys.add(name)
                profile_count += checked
                order_count += orders
                if m <= n:
                    b, alpha, c = lift(n, required, a)
                else:
                    b, alpha, c = F(1, 2), F(0), F(1, 2)
                print(
                    m,
                    n,
                    "full" if required else "opt ",
                    "PSF" if psf else "IC ",
                    a,
                    b,
                    alpha,
                    c,
                    checked,
                    flush=True,
                )
    coverage = len(checked_keys), profile_count, order_count
    if checked_keys != set(bundle) or coverage != (26, 1586, 34796):
        raise ArithmeticError("incomplete certificate or replay coverage")
    print("Arbitrary incomplete graphs, optional service, exact for every m >= 1")
    for n in (2, 3, 4, 5):
        print("n", n, "IC = PSF =", incomplete_check(n))
    # Optimal bases can differ. Display the first labeled profile witnessing the gap.
    witness_lp = FavoriteLP(3, 3)
    witness_x = unpack(bundle["3,3,0,0"][0], len(witness_lp.columns))
    for profile in product(range(3), repeat=3):
        service, _, _ = witness_lp.enumerate_profile(profile, witness_x)
        if any(row != service[0] for row in service):
            weights = [
                [3 - i if s == fav else 0 for s in range(3)]
                for i, fav in enumerate(profile)
            ]
            print("Complete 3x3 optional witness, user rows", weights)
            show_example(weights, False, bundle)
            break
    else:
        raise ArithmeticError("expected a position-server fairness witness")
    if args.generate:
        with TemporaryDirectory(dir=CERTS.parent) as tmp:
            candidate = Path(tmp) / CERTS.name
            candidate.write_text(json.dumps(bundle, separators=(",", ":")) + "\n")
            candidate.replace(CERTS)
    print("All primal, dual and online replay checks passed.")
