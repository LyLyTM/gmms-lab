"""Groupwise/pairwise maximin shares, exact at small scale.

Reconstruction from the abstract of arXiv:2612.33791 only (not a
replication): indivisible goods, additive valuations, complete
allocations.  For an allocation A and a subset S of agents, agent
i in S compares v_i(A_i) against her maximin share in the subinstance
(S, union of A_j for j in S).  GMMS takes the worst ratio over all
subsets, PMMS over all pairs, plain MMS over the full set only.
EF1: envy toward any bundle disappears after removing one good.

Everything is exact: bundle values are integers, ratios are
``Fraction`` objects, MMS values come from a subset DP, and the best
achievable alpha is found by enumerating every complete allocation.
"""

from fractions import Fraction
from itertools import combinations, permutations, product


class Instance:
    """Additive valuations: values[i][g] >= 0 integers."""

    def __init__(self, values):
        self.values = tuple(tuple(int(x) for x in row) for row in values)
        self.n = len(self.values)
        self.m = len(self.values[0]) if self.n else 0
        assert self.n >= 1 and self.m >= 1
        assert all(len(row) == self.m for row in self.values)
        assert all(x >= 0 for row in self.values for x in row)
        # val[i][mask]: value of bundle mask for agent i
        self.val = []
        for i in range(self.n):
            row = [0] * (1 << self.m)
            for mask in range(1, 1 << self.m):
                low = mask & -mask
                g = low.bit_length() - 1
                row[mask] = row[mask ^ low] + self.values[i][g]
            self.val.append(row)
        self._mms_cache = {}

    def full_mask(self):
        return (1 << self.m) - 1

    def mms(self, i, k, mask):
        """Maximin share of agent i splitting ``mask`` into k bundles."""
        if k <= 1:
            return self.val[i][mask]
        if mask == 0:
            return 0
        key = (i, k, mask)
        got = self._mms_cache.get(key)
        if got is not None:
            return got
        low = mask & -mask
        rest = mask ^ low
        best = 0
        sub = rest
        while True:
            bundle = sub | low
            cand = min(self.val[i][bundle], self.mms(i, k - 1, mask ^ bundle))
            if cand > best:
                best = cand
            if sub == 0:
                break
            sub = (sub - 1) & rest
        self._mms_cache[key] = best
        return best

    def allocations(self):
        """Yield every complete allocation as a tuple of bundle masks."""
        for assign in product(range(self.n), repeat=self.m):
            bundles = [0] * self.n
            for g, i in enumerate(assign):
                bundles[i] |= 1 << g
            yield tuple(bundles)


def _ratio(num, den):
    if den == 0:
        return None  # no constraint: share is zero
    return Fraction(num, den)


def alpha_of(inst, alloc, kind):
    """Worst MMS ratio of ``alloc``; kind in {'mms', 'pmms', 'gmms'}.

    Returns a Fraction, or None if every relevant share is zero
    (vacuously fair).  Singleton subsets always give ratio 1 and are
    skipped.
    """
    n = inst.n
    if kind == "mms":
        subsets = [tuple(range(n))]
    elif kind == "pmms":
        subsets = list(combinations(range(n), 2))
    elif kind == "gmms":
        subsets = [s for r in range(2, n + 1) for s in combinations(range(n), r)]
    else:
        raise ValueError(kind)
    worst = None
    for s in subsets:
        union = 0
        for j in s:
            union |= alloc[j]
        for i in s:
            r = _ratio(inst.val[i][alloc[i]], inst.mms(i, len(s), union))
            if r is not None and (worst is None or r < worst):
                worst = r
    return worst


def is_ef1(inst, alloc):
    for i in range(inst.n):
        own = inst.val[i][alloc[i]]
        for j in range(inst.n):
            if i == j:
                continue
            bundle = alloc[j]
            if bundle == 0:
                continue
            # removing the best single good for i is the kindest cut
            best_cut = max(inst.values[i][g] for g in range(inst.m)
                           if bundle >> g & 1)
            if own < inst.val[i][bundle] - best_cut:
                return False
    return True


def is_efx(inst, alloc):
    """Envy-free up to any single good (stronger than EF1)."""
    for i in range(inst.n):
        own = inst.val[i][alloc[i]]
        for j in range(inst.n):
            if i == j:
                continue
            bundle = alloc[j]
            for g in range(inst.m):
                if bundle >> g & 1 and inst.values[i][g] > 0:
                    if own < inst.val[i][bundle] - inst.values[i][g]:
                        return False
    return True


def utilities(inst, alloc):
    return tuple(inst.val[i][alloc[i]] for i in range(inst.n))


def welfare(inst, alloc):
    return sum(utilities(inst, alloc))


def best_alpha(inst, kind, require_ef1=False):
    """Exact best achievable alpha and one allocation attaining it."""
    best = None
    best_alloc = None
    for alloc in inst.allocations():
        if require_ef1 and not is_ef1(inst, alloc):
            continue
        a = alpha_of(inst, alloc, kind)
        if a is None:
            a = Fraction(10 ** 9)  # vacuous: treat as unbounded
        if best is None or a > best:
            best = a
            best_alloc = alloc
    return best, best_alloc


def best_welfare_under(inst, kind, alpha_floor, require_ef1=False):
    """Max utilitarian welfare among allocations meeting alpha_floor."""
    best = None
    best_alloc = None
    for alloc in inst.allocations():
        if require_ef1 and not is_ef1(inst, alloc):
            continue
        a = alpha_of(inst, alloc, kind)
        if a is not None and a < alpha_floor:
            continue
        w = welfare(inst, alloc)
        if best is None or w > best:
            best = w
            best_alloc = alloc
    return best, best_alloc


# ---------------------------------------------------------------- mechanisms

def mnw(inst):
    """Maximum Nash welfare: max product of utilities.

    Ties (and the all-zero-product degenerate case) break toward
    higher welfare, then higher minimum utility.
    """
    best_key = None
    best_alloc = None
    for alloc in inst.allocations():
        u = utilities(inst, alloc)
        prod = 1
        for x in u:
            prod *= x
        key = (prod, sum(u), min(u))
        if best_key is None or key > best_key:
            best_key = key
            best_alloc = alloc
    return best_alloc


def utilitarian(inst):
    """Each good to an agent valuing it most (welfare optimum)."""
    bundles = [0] * inst.n
    for g in range(inst.m):
        i = max(range(inst.n), key=lambda a: (inst.values[a][g], -a))
        bundles[i] |= 1 << g
    return tuple(bundles)


def round_robin(inst, order=None):
    order = list(range(inst.n)) if order is None else list(order)
    remaining = set(range(inst.m))
    bundles = [0] * inst.n
    turn = 0
    while remaining:
        i = order[turn % inst.n]
        g = max(remaining, key=lambda x: (inst.values[i][x], -x))
        bundles[i] |= 1 << g
        remaining.remove(g)
        turn += 1
    return tuple(bundles)


def _envy_sources(inst, bundles):
    """Agents nobody envies: safe recipients for the next good.

    After a source receives one more good, anyone envying her new
    bundle stops envying once that single good is removed (she was
    not envied before), which is exactly what EF1 needs.
    """
    envied = [False] * inst.n
    for i in range(inst.n):
        for j in range(inst.n):
            if i != j and inst.val[i][bundles[i]] < inst.val[i][bundles[j]]:
                envied[j] = True
    return [i for i in range(inst.n) if not envied[i]]


def _find_envy_cycle(inst, bundles):
    """A directed cycle in the full envy graph, or None if acyclic."""
    adj = {i: [j for j in range(inst.n)
               if j != i and inst.val[i][bundles[i]] < inst.val[i][bundles[j]]]
           for i in range(inst.n)}
    color = [0] * inst.n  # 0 unvisited, 1 on stack, 2 done
    stack = []

    def dfs(u):
        color[u] = 1
        stack.append(u)
        for w in adj[u]:
            if color[w] == 1:
                return stack[stack.index(w):]
            if color[w] == 0:
                got = dfs(w)
                if got is not None:
                    return got
        stack.pop()
        color[u] = 2
        return None

    for s in range(inst.n):
        if color[s] == 0:
            got = dfs(s)
            if got is not None:
                return got
    return None


def _eliminate_cycles(inst, bundles):
    """Rotate bundles along envy cycles until the envy graph is acyclic.

    Each agent on a cycle receives a bundle she envies, so her utility
    strictly rises; the process terminates and preserves EF1.
    """
    bundles = list(bundles)
    while True:
        cycle = _find_envy_cycle(inst, bundles)
        if cycle is None:
            return bundles
        old = list(bundles)
        for idx, i in enumerate(cycle):
            bundles[i] = old[cycle[(idx + 1) % len(cycle)]]


def envy_cycle_elimination(inst, goods_order=None, initial=None):
    """Classic ECE: sources of the envy graph pick next, cycles rotate.

    Goods are handed out in ``goods_order`` (default: descending max
    value).  ``initial`` optionally seeds partial bundles (used by the
    matching-first variant); those goods are removed from the pool.
    """
    bundles = [0] * inst.n if initial is None else list(initial)
    taken = 0
    for b in bundles:
        taken |= b
    if goods_order is None:
        goods_order = sorted(range(inst.m),
                             key=lambda g: (-max(inst.values[i][g]
                                                 for i in range(inst.n)), g))
    for g in goods_order:
        if taken >> g & 1:
            continue
        bundles = _eliminate_cycles(inst, bundles)
        sources = _envy_sources(inst, bundles)
        # source who values the good most picks it (ties: lowest index)
        i = max(sources, key=lambda a: (inst.values[a][g], -a))
        bundles[i] |= 1 << g
    bundles = _eliminate_cycles(inst, bundles)
    return tuple(bundles)


def priced_matching_ece(inst):
    """Matching-first reconstruction in the spirit of the abstract.

    Price proxy p_g = max_j v_j(g) bounds every agent's value for g.
    Match agents to distinct goods maximising the worst ratio
    v_i(g)/p_g (exact, over all injective matchings), then run envy
    cycle elimination for the remaining goods.
    """
    n, m = inst.n, inst.m
    price = [max(inst.values[i][g] for i in range(n)) for g in range(m)]
    best = None
    best_match = None
    # agents matched in order to distinct goods; extra agents unmatched
    k = min(n, m)
    for goods in permutations(range(m), k):
        ratios = []
        for i in range(k):
            g = goods[i]
            ratios.append(Fraction(inst.values[i][g], price[g])
                          if price[g] else Fraction(1))
        key = (min(ratios), sum(ratios))
        if best is None or key > best:
            best = key
            best_match = goods
    bundles = [0] * n
    for i, g in enumerate(best_match):
        bundles[i] |= 1 << g
    return envy_cycle_elimination(inst, initial=bundles)


def sequential_best_worst(inst):
    """Best/worst GMMS alpha over all picking orders (round-robin)."""
    alphas = []
    for order in permutations(range(inst.n)):
        a = alpha_of(inst, round_robin(inst, order), "gmms")
        if a is not None:
            alphas.append(a)
    return (min(alphas), max(alphas)) if alphas else (None, None)


# ---------------------------------------------------------------- fast census

_SUBSETS = {}


def _subsets(n, kind):
    key = (n, kind)
    if key not in _SUBSETS:
        if kind == "mms":
            subs = [tuple(range(n))]
        elif kind == "pmms":
            subs = list(combinations(range(n), 2))
        else:
            subs = [s for r in range(2, n + 1)
                    for s in combinations(range(n), r)]
        _SUBSETS[key] = subs
    return _SUBSETS[key]


def _alpha_pair(inst, alloc, kind):
    """Worst ratio as an unreduced (num, den) pair, or None."""
    worst = None
    for s in _subsets(inst.n, kind):
        union = 0
        for j in s:
            union |= alloc[j]
        k = len(s)
        for i in s:
            den = inst.mms(i, k, union)
            if den == 0:
                continue
            num = inst.val[i][alloc[i]]
            if worst is None or num * worst[1] < worst[0] * den:
                worst = (num, den)
    return worst


def _pair_better(cand, cur):
    """cand/cur are (num, den) with den 0 meaning unbounded."""
    if cur is None:
        return True
    if cand[1] == 0:
        return cur[1] != 0
    if cur[1] == 0:
        return False
    return cand[0] * cur[1] > cur[0] * cand[1]


def best_alphas(inst):
    """One enumeration: best alpha for mms/pmms/gmms, with and without EF1.

    Returns dict kind -> (Fraction alpha, allocation); kinds are
    'mms', 'pmms', 'gmms', 'pmms_ef1', 'gmms_ef1'.
    """
    kinds = ("mms", "pmms", "gmms")
    best = {k: None for k in kinds + ("pmms_ef1", "gmms_ef1")}
    best_alloc = {}
    for alloc in inst.allocations():
        ef1 = None
        for k in kinds:
            p = _alpha_pair(inst, alloc, k)
            cand = (1, 0) if p is None else p
            if _pair_better(cand, best[k]):
                best[k] = cand
                best_alloc[k] = alloc
            if k in ("pmms", "gmms"):
                if ef1 is None:
                    ef1 = is_ef1(inst, alloc)
                if ef1 and _pair_better(cand, best[k + "_ef1"]):
                    best[k + "_ef1"] = cand
                    best_alloc[k + "_ef1"] = alloc
    out = {}
    for k, p in best.items():
        alpha = Fraction(10 ** 9) if p[1] == 0 else Fraction(p[0], p[1])
        out[k] = (alpha, best_alloc[k])
    return out
