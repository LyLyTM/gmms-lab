"""Eight exact tables for groupwise/pairwise maximin shares.

Run: python3 -m benchmarks.bench
All ratios are exact Fractions; decimals are printed for reading.
"""

import random
import statistics
from fractions import Fraction

from gmms.core import (
    Instance, alpha_of, best_alphas, best_welfare_under,
    envy_cycle_elimination, is_ef1, mnw, priced_matching_ece,
    round_robin, sequential_best_worst, utilitarian, welfare,
)

MECHS = {
    "mnw": mnw,
    "round-robin": round_robin,
    "ece": envy_cycle_elimination,
    "matching+ece": priced_matching_ece,
    "utilitarian": utilitarian,
}


def fmt(x):
    if x is None:
        return "-"
    if isinstance(x, Fraction):
        return f"{float(x):.4f} ({x})" if x.denominator != 1 else f"{float(x):.4f}"
    return f"{x:.4f}"


def census(rng, n, m, cnt, gen):
    return [Instance([[gen() for _ in range(m)] for _ in range(n)])
            for _ in range(cnt)]


def table1():
    print("== 1. Best achievable alpha* (exact enumeration) ==")
    rng = random.Random(101)
    for n, m, hi, cnt in [(2, 6, 9, 60), (3, 7, 5, 60), (3, 8, 10, 40),
                          (4, 7, 5, 25)]:
        insts = census(rng, n, m, cnt, lambda: rng.randint(1, hi))
        rows = {k: [] for k in ("mms", "pmms", "gmms", "gmms_ef1")}
        for inst in insts:
            ba = best_alphas(inst)
            for k in rows:
                rows[k].append(ba[k][0])
        print(f" n={n} m={m} values 1..{hi}, {cnt} instances")
        for k, v in rows.items():
            ge1 = sum(1 for x in v if x >= 1)
            print(f"   {k:9s} min {fmt(min(v)):>16s}  median "
                  f"{fmt(statistics.median(v)):>16s}  alpha*>=1: {ge1}/{cnt}")


def table2():
    print("== 2. Adversarial hill-climb minimising alpha*_gmms ==")
    rng = random.Random(202)
    for n, m, hi, steps in [(3, 7, 4, 500), (3, 9, 4, 150)]:
        vals = [[rng.randint(0, hi) for _ in range(m)] for _ in range(n)]
        cur = best_alphas(Instance(vals))["gmms"][0]
        best, bestv = cur, [row[:] for row in vals]
        for _ in range(steps):
            i, g = rng.randrange(n), rng.randrange(m)
            old = vals[i][g]
            vals[i][g] = rng.randint(0, hi)
            a = best_alphas(Instance(vals))["gmms"][0]
            if a <= cur or rng.random() < 0.02:
                cur = a
                if a < best:
                    best, bestv = a, [row[:] for row in vals]
            else:
                vals[i][g] = old
        ba = best_alphas(Instance(bestv))
        print(f" n={n} m={m} values 0..{hi}, {steps} mutations: "
              f"best alpha*_gmms {fmt(best)}")
        print(f"   instance {bestv}")
        print("   " + "  ".join(f"{k}={fmt(v[0])}" for k, v in ba.items()))


def table3():
    print("== 3. Mechanisms: alpha achieved, EF1 rate, threshold breaks ==")
    rng = random.Random(303)
    for n, m, hi, cnt in [(3, 8, 10, 60), (4, 8, 10, 30)]:
        insts = census(rng, n, m, cnt, lambda: rng.randint(1, hi))
        print(f" n={n} m={m} values 1..{hi}, {cnt} instances")
        for name, f in MECHS.items():
            gs, ps, ef1 = [], [], 0
            for inst in insts:
                alloc = f(inst)
                gs.append(alpha_of(inst, alloc, "gmms"))
                ps.append(alpha_of(inst, alloc, "pmms"))
                ef1 += is_ef1(inst, alloc)
            print(f"   {name:13s} gmms min {fmt(min(gs)):>14s} mean "
                  f"{float(statistics.mean(gs)):.4f} <2/3 "
                  f"{sum(1 for x in gs if x < Fraction(2, 3))}/{cnt} | "
                  f"pmms min {fmt(min(ps)):>14s} <4/5 "
                  f"{sum(1 for x in ps if x < Fraction(4, 5))}/{cnt} | "
                  f"EF1 {ef1}/{cnt}")


def table4():
    print("== 4. Mechanism gap to alpha* and welfare ratio (n=3, m=8) ==")
    rng = random.Random(404)
    insts = census(rng, 3, 8, 40, lambda: rng.randint(1, 10))
    for name, f in MECHS.items():
        gaps, wratio, hit = [], [], 0
        for inst in insts:
            star = best_alphas(inst)["gmms"][0]
            alloc = f(inst)
            a = alpha_of(inst, alloc, "gmms")
            gaps.append(float(star - a))
            hit += a >= star
            wratio.append(welfare(inst, alloc)
                          / welfare(inst, utilitarian(inst)))
        print(f"   {name:13s} mean gap {statistics.mean(gaps):.4f} "
              f"max gap {max(gaps):.4f} hits alpha* {hit}/40 "
              f"welfare/utilitarian mean {statistics.mean(wratio):.4f} "
              f"min {min(wratio):.4f}")


def table5():
    print("== 5. Price of fairness: welfare under alpha floors (n=3, m=8) ==")
    rng = random.Random(505)
    insts = census(rng, 3, 8, 40, lambda: rng.randint(1, 10))
    floors = [("gmms>=2/3 + EF1", "gmms", Fraction(2, 3), True),
              ("pmms>=4/5", "pmms", Fraction(4, 5), False),
              ("gmms>=1 + EF1", "gmms", Fraction(1), True),
              ("gmms>=1", "gmms", Fraction(1), False)]
    for label, kind, floor, ef1 in floors:
        ratios, feasible = [], 0
        for inst in insts:
            w, _ = best_welfare_under(inst, kind, floor, require_ef1=ef1)
            if w is not None:
                feasible += 1
                ratios.append(w / welfare(inst, utilitarian(inst)))
        print(f"   {label:16s} feasible {feasible}/40  welfare ratio "
              f"mean {statistics.mean(ratios):.4f} min {min(ratios):.4f}")


def table6():
    print("== 6. Picking-order sensitivity ==")
    rng = random.Random(606)
    insts = census(rng, 3, 8, 40, lambda: rng.randint(1, 10))
    spreads, worst_orders = [], []
    for inst in insts:
        lo, hi = sequential_best_worst(inst)
        spreads.append(float(hi - lo))
        worst_orders.append(float(lo))
    print(f" round-robin over all 6 orders (n=3,m=8): alpha_gmms spread "
          f"mean {statistics.mean(spreads):.4f} max {max(spreads):.4f}; "
          f"worst order min {min(worst_orders):.4f}")
    # ECE goods order: descending max value vs ascending vs random
    for label, order_fn in [
            ("descending", lambda inst: sorted(
                range(inst.m),
                key=lambda g: (-max(inst.values[i][g]
                                    for i in range(inst.n)), g))),
            ("ascending", lambda inst: sorted(
                range(inst.m),
                key=lambda g: (max(inst.values[i][g]
                                   for i in range(inst.n)), g))),
            ("input", lambda inst: list(range(inst.m)))]:
        gs = []
        for inst in insts:
            alloc = envy_cycle_elimination(inst, goods_order=order_fn(inst))
            gs.append(alpha_of(inst, alloc, "gmms"))
        print(f" ece goods {label:11s}: gmms min {fmt(min(gs)):>14s} "
              f"mean {float(statistics.mean(gs)):.4f}")


def table7():
    print("== 7. Structured valuations ==")
    rng = random.Random(707)
    families = [
        ("binary 0/1", 3, 8, lambda: rng.randint(0, 1)),
        ("zero-inflated", 3, 8, lambda: rng.choice([0, 0, 0, 1, 5, 9])),
        ("identical", 3, 8, None),
        ("one dominant good", 3, 7, None),
    ]
    for label, n, m, gen in families:
        if label == "identical":
            insts = []
            for _ in range(40):
                row = [rng.randint(1, 10) for _ in range(m)]
                insts.append(Instance([row[:] for _ in range(n)]))
        elif label == "one dominant good":
            insts = []
            for _ in range(40):
                vals = [[rng.randint(1, 3) for _ in range(m)]
                        for _ in range(n)]
                for i in range(n):
                    vals[i][0] = rng.randint(15, 30)
                insts.append(Instance(vals))
        else:
            insts = census(rng, n, m, 40, gen)
        stars = [best_alphas(inst)["gmms"][0] for inst in insts]
        match = [alpha_of(inst, priced_matching_ece(inst), "gmms")
                 for inst in insts]
        mnws = [alpha_of(inst, mnw(inst), "gmms") for inst in insts]
        print(f" {label:18s} alpha*_gmms min {fmt(min(stars)):>14s} | "
              f"matching+ece min {fmt(min(match)):>14s} | "
              f"mnw min {fmt(min(mnws)):>14s}")


def table8():
    print("== 8. Scaling in m (n=3, values 1..10) ==")
    rng = random.Random(808)
    for m, cnt in [(6, 40), (8, 40), (9, 20), (10, 10)]:
        insts = census(rng, 3, m, cnt, lambda: rng.randint(1, 10))
        stars = [best_alphas(inst)["gmms"][0] for inst in insts]
        match = [alpha_of(inst, priced_matching_ece(inst), "gmms")
                 for inst in insts]
        eces = [alpha_of(inst, envy_cycle_elimination(inst), "gmms")
                for inst in insts]
        print(f" m={m:2d} ({cnt} inst): alpha* min {fmt(min(stars)):>14s} "
              f"median {fmt(statistics.median(stars)):>14s} | "
              f"matching+ece min {fmt(min(match)):>14s} | "
              f"ece min {fmt(min(eces)):>14s}")


if __name__ == "__main__":
    for fn in (table1, table2, table3, table4, table5, table6, table7,
               table8):
        fn()
