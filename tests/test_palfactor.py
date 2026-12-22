import itertools
import random
import unittest

from palfactor.core import (
    anneal_extremal,
    census,
    census_summary,
    extremal_factors,
    is_palindrome,
    manacher_radii,
    palindromic_substrings,
    periodic_profile,
    pl_all_substrings,
    pl_table,
    pl_word,
    pl_word_naive,
    prefix_profile,
    psf,
    random_word,
    shortest_extremal,
)


class TestPalindromicLength(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(pl_word(""), 0)
        self.assertEqual(pl_word("a"), 1)
        self.assertEqual(pl_word("aa"), 1)
        self.assertEqual(pl_word("ab"), 2)
        self.assertEqual(pl_word("abca"), 4)
        self.assertEqual(pl_word("abccbx"), 3)   # a | bccb | x
        self.assertEqual(pl_word("01011001011"), 5)

    def test_manacher_against_naive(self):
        rng = random.Random(11)
        for n in range(1, 30):
            for _ in range(30):
                s = random_word(n, 2, rng)
                got = set(palindromic_substrings(s))
                want = {(i, j) for i in range(n) for j in range(i + 1, n + 1)
                        if is_palindrome(s[i:j])}
                self.assertEqual(got, want)

    def test_pl_against_naive_oracle(self):
        rng = random.Random(12)
        for base in (2, 3):
            for n in range(1, 36):
                for _ in range(25):
                    s = random_word(n, base, rng)
                    self.assertEqual(pl_word(s), pl_word_naive(s))

    def test_pl_all_substrings_against_oracle(self):
        rng = random.Random(13)
        for _ in range(60):
            s = random_word(14, 2, rng)
            pl = pl_all_substrings(s)
            for (i, j), v in pl.items():
                self.assertEqual(v, pl_word_naive(s[i:j]))

    def test_prefix_profile(self):
        s = "01101011001011"
        prof = prefix_profile(s)
        self.assertEqual(prof, [pl_word_naive(s[:k])
                                for k in range(1, len(s) + 1)])
        self.assertEqual(max(prof), 3)


class TestPSF(unittest.TestCase):
    def test_known_words(self):
        self.assertEqual(psf("0"), (1, 1, 1))
        self.assertEqual(psf("0010011"), (2, 3, 3))       # extremal P=2
        self.assertEqual(psf("01101011001011"), (3, 5, 5))  # extremal P=3
        self.assertEqual(psf("0120210210"), (4, 7, 7))      # ternary P=4

    def test_bound_and_order_on_random_words(self):
        rng = random.Random(14)
        for base in (2, 3):
            for n in (5, 17, 40, 80):
                for _ in range(40):
                    s = random_word(n, base, rng)
                    P, S, F = psf(s)
                    self.assertLessEqual(F, 2 * P - 1)   # the paper's bound
                    self.assertLessEqual(F, 2 * S - 1)   # applied to reversal
                    self.assertGreaterEqual(F, max(P, S))

    def test_reversal_swaps_p_and_s(self):
        rng = random.Random(15)
        for _ in range(50):
            s = random_word(25, 2, rng)
            P, S, F = psf(s)
            self.assertEqual(psf(s[::-1]), (S, P, F))

    def test_extremal_factors(self):
        facs = extremal_factors("01101011001011")
        self.assertEqual(facs, [(3, 14, "01011001011")])
        for i, j, u in facs:
            self.assertEqual(pl_word(u), 5)


class TestCensus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pl2 = pl_table(2, 14)
        cls.cen2 = census(2, 14, cls.pl2)

    def test_pl_table_against_pl_word(self):
        for length in range(1, 13):
            for code in range(2 ** length):
                s = format(code, "0%db" % length)
                self.assertEqual(self.pl2[length][code], pl_word(s))

    def test_census_totals_and_bound(self):
        for length, counter in self.cen2.items():
            self.assertEqual(sum(counter.values()), 2 ** length)
            for (P, S, F) in counter:
                self.assertLessEqual(F, 2 * P - 1)
                self.assertLessEqual(F, 2 * S - 1)
                self.assertGreaterEqual(F, max(P, S))

    def test_census_against_brute_force(self):
        # Recompute length <= 10 by calling psf on every word.
        for length in range(1, 11):
            want = {}
            for bits in itertools.product("01", repeat=length):
                key = psf("".join(bits))
                want[key] = want.get(key, 0) + 1
            self.assertEqual(dict(self.cen2[length]), want)

    def test_p_s_marginals_agree(self):
        # Reversal is a bijection swapping P and S.
        for length, counter in self.cen2.items():
            for (P, S, F), c in counter.items():
                self.assertEqual(counter[(S, P, F)], c)

    def test_headline_numbers(self):
        s14 = census_summary(self.cen2[14])
        self.assertEqual(s14["max_p"], 6)
        self.assertEqual(s14["max_f_minus_p"], 2)
        self.assertEqual(s14["max_f_minus_2p_minus_1"], 0)

    def test_shortest_extremal_binary(self):
        found = shortest_extremal(2, 14, self.pl2)
        self.assertEqual(found[1][:2], (1, "0"))
        self.assertEqual(found[2][0], 7)
        self.assertEqual(found[2][2], 8)
        self.assertEqual(found[3], (14, "01101011001011", 2))
        self.assertNotIn(4, found)  # no extremal P=4 word of length <= 14

    def test_ternary_census_small(self):
        pl3 = pl_table(3, 9)
        cen3 = census(3, 9, pl3)
        for length, counter in cen3.items():
            self.assertEqual(sum(counter.values()), 3 ** length)
            for (P, S, F) in counter:
                self.assertLessEqual(F, 2 * P - 1)
        found = shortest_extremal(3, 9, pl3)
        self.assertEqual(found[2][0], 4)
        self.assertEqual(found[3][0], 7)


class TestPeriodicAndSearch(unittest.TestCase):
    def test_period_at_most_five_bounded(self):
        # Every binary pattern of period <= 5 has P <= 3 on long prefixes.
        for per in range(1, 6):
            for bits in itertools.product("01", repeat=per):
                pat = "".join(bits)
                s = (pat * 40)[:160]
                P, S, F = psf(s)
                self.assertLessEqual(P, 3, pat)

    def test_period_six_unbounded_patterns(self):
        # Exactly the rotations/complements of 011010 grow linearly.
        unbounded = []
        for bits in itertools.product("01", repeat=6):
            pat = "".join(bits)
            if pat[0] != "0":
                continue
            if pat[:3] == pat[3:]:
                continue  # smaller period
            P, S, F = psf((pat * 20)[:96])
            if P > 3:
                unbounded.append(pat)
                self.assertEqual((P, F), (32, 32))
        self.assertEqual(sorted(unbounded),
                         ["001011", "001101", "010011",
                          "010110", "011001", "011010"])

    def test_periodic_profile_growth(self):
        prof = periodic_profile("011010", 96)
        self.assertEqual(prof[-1], (96, 32, 32))

    def test_anneal_finds_small_extremal(self):
        score, P, F, word = anneal_extremal(16, 3, steps=6000, seed=3,
                                            restarts=2)
        self.assertEqual((P, F), (3, 5))
        self.assertEqual(psf(word), (3, psf(word)[1], 5))


if __name__ == "__main__":
    unittest.main()


class TestConstruction(unittest.TestCase):
    def test_extremal_construction(self):
        from palfactor.core import extremal_construction
        for p in range(5, 17):
            w = extremal_construction(p)
            P, S, F = psf(w)
            self.assertEqual((P, F), (p, 2 * p - 1))
