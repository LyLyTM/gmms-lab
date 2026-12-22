import random
import unittest
from fractions import Fraction

from gmms.core import (
    Instance, alpha_of, best_alpha, best_alphas, best_welfare_under,
    envy_cycle_elimination, is_ef1, is_efx, mnw, priced_matching_ece,
    round_robin, sequential_best_worst, utilities, utilitarian, welfare,
)


def random_inst(rng, n, m, hi=9, lo=1):
    return Instance([[rng.randint(lo, hi) for _ in range(m)]
                     for _ in range(n)])


class TestMms(unittest.TestCase):
    def test_mms_two_bundles(self):
        inst = Instance([[3, 3, 2, 2, 2]])
        self.assertEqual(inst.mms(0, 2, inst.full_mask()), 6)
        self.assertEqual(inst.mms(0, 1, inst.full_mask()), 12)
        self.assertEqual(inst.mms(0, 3, inst.full_mask()), 3)

    def test_mms_empty_and_singleton(self):
        inst = Instance([[5, 1], [1, 5]])
        self.assertEqual(inst.mms(0, 2, 0), 0)
        self.assertEqual(inst.mms(0, 2, 0b01), 0)  # one bundle stays empty

    def test_alpha_ordering(self):
        # GMMS constrains every subset, PMMS only pairs, MMS only all:
        # alpha_gmms <= alpha_pmms and alpha_gmms <= alpha_mms per alloc.
        rng = random.Random(5)
        for _ in range(30):
            inst = random_inst(rng, 3, 7)
            for alloc in list(inst.allocations())[::37]:
                g = alpha_of(inst, alloc, "gmms")
                p = alpha_of(inst, alloc, "pmms")
                f = alpha_of(inst, alloc, "mms")
                if g is not None and p is not None:
                    self.assertLessEqual(g, p)
                if g is not None and f is not None:
                    self.assertLessEqual(g, f)

    def test_two_agents_alpha_at_least_one(self):
        # Cut-and-choose: with two agents an MMS (=PMMS=GMMS)
        # allocation always exists, so the best alpha is >= 1.
        rng = random.Random(6)
        for _ in range(40):
            inst = random_inst(rng, 2, 6)
            ba = best_alphas(inst)
            self.assertGreaterEqual(ba["gmms"][0], 1)
            self.assertEqual(ba["gmms"][0], ba["pmms"][0])
            self.assertEqual(ba["gmms"][0], ba["mms"][0])

    def test_best_alphas_matches_best_alpha(self):
        rng = random.Random(7)
        for _ in range(15):
            inst = random_inst(rng, 3, 6)
            ba = best_alphas(inst)
            for kind in ("mms", "pmms", "gmms"):
                self.assertEqual(ba[kind][0], best_alpha(inst, kind)[0])
            self.assertEqual(ba["gmms_ef1"][0],
                             best_alpha(inst, "gmms", require_ef1=True)[0])

    def test_ef1_constraint_never_helps_alpha(self):
        rng = random.Random(8)
        for _ in range(20):
            inst = random_inst(rng, 3, 7)
            ba = best_alphas(inst)
            self.assertLessEqual(ba["gmms_ef1"][0], ba["gmms"][0])
            self.assertLessEqual(ba["pmms_ef1"][0], ba["pmms"][0])
            self.assertTrue(is_ef1(inst, ba["gmms_ef1"][1]))

    def test_identical_valuations_mms(self):
        inst = Instance([[4, 4, 4, 4]] * 3)
        ba = best_alphas(inst)
        self.assertGreaterEqual(ba["mms"][0], 1)


class TestMechanisms(unittest.TestCase):
    def test_allocations_are_complete_partitions(self):
        rng = random.Random(9)
        mechs = [mnw, utilitarian, round_robin, envy_cycle_elimination,
                 priced_matching_ece]
        for _ in range(25):
            inst = random_inst(rng, 4, 8)
            for f in mechs:
                alloc = f(inst)
                union = 0
                count = 0
                for b in alloc:
                    union |= b
                    count += bin(b).count("1")
                self.assertEqual(union, inst.full_mask())
                self.assertEqual(count, inst.m)

    def test_ece_always_ef1(self):
        # Regression: cycle detection must use the full envy graph;
        # following one arbitrary envy edge misses cycles and can
        # leave every agent envied (no safe recipient).
        rng = random.Random(11)
        for _ in range(60):
            inst = random_inst(rng, 3, 8, hi=10)
            self.assertTrue(is_ef1(inst, envy_cycle_elimination(inst)))
            self.assertTrue(is_ef1(inst, priced_matching_ece(inst)))

    def test_ece_regression_instance(self):
        inst = Instance([[7, 2, 10, 4, 5, 6, 2, 5],
                         [6, 1, 7, 2, 3, 4, 2, 1],
                         [1, 8, 8, 3, 9, 4, 8, 9]])
        alloc = envy_cycle_elimination(inst)
        self.assertTrue(is_ef1(inst, alloc))

    def test_round_robin_ef1(self):
        rng = random.Random(12)
        for _ in range(40):
            inst = random_inst(rng, 4, 9)
            self.assertTrue(is_ef1(inst, round_robin(inst)))

    def test_mnw_ef1_positive_values(self):
        rng = random.Random(13)
        for _ in range(30):
            inst = random_inst(rng, 3, 8)
            self.assertTrue(is_ef1(inst, mnw(inst)))

    def test_utilitarian_is_welfare_optimum(self):
        rng = random.Random(14)
        for _ in range(20):
            inst = random_inst(rng, 3, 7)
            best = max(welfare(inst, a) for a in inst.allocations())
            self.assertEqual(welfare(inst, utilitarian(inst)), best)

    def test_mnw_maximises_product(self):
        rng = random.Random(15)
        for _ in range(20):
            inst = random_inst(rng, 3, 7)
            def prod(a):
                p = 1
                for x in utilities(inst, a):
                    p *= x
                return p
            best = max(prod(a) for a in inst.allocations())
            self.assertEqual(prod(mnw(inst)), best)

    def test_efx_implies_ef1(self):
        rng = random.Random(16)
        for _ in range(20):
            inst = random_inst(rng, 3, 6)
            for alloc in list(inst.allocations())[::53]:
                if is_efx(inst, alloc):
                    self.assertTrue(is_ef1(inst, alloc))

    def test_sequential_order_spread(self):
        inst = Instance([[9, 1, 1, 1], [8, 8, 1, 1], [7, 7, 7, 1]])
        lo, hi = sequential_best_worst(inst)
        self.assertLessEqual(lo, hi)


class TestWelfareUnderFairness(unittest.TestCase):
    def test_floor_zero_recovers_utilitarian(self):
        rng = random.Random(17)
        for _ in range(10):
            inst = random_inst(rng, 3, 7)
            w, _ = best_welfare_under(inst, "gmms", Fraction(0))
            self.assertEqual(w, welfare(inst, utilitarian(inst)))

    def test_higher_floor_never_more_welfare(self):
        rng = random.Random(18)
        for _ in range(10):
            inst = random_inst(rng, 3, 7)
            w1, _ = best_welfare_under(inst, "gmms", Fraction(2, 3),
                                       require_ef1=True)
            w2, _ = best_welfare_under(inst, "gmms", Fraction(1),
                                       require_ef1=True)
            if w2 is not None:
                self.assertLessEqual(w2, w1)


if __name__ == "__main__":
    unittest.main()
