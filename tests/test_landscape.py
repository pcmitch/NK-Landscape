import unittest

from nk_landscape import NKLandscape, analyse_exhaustive


class TestNKLandscape(unittest.TestCase):
    def test_fitness_is_between_zero_and_one(self):
        landscape = NKLandscape(6, 2, seed=7)
        value = landscape.fitness("010101")
        self.assertGreaterEqual(value, 0.0)
        self.assertLessEqual(value, 1.0)

    def test_reproducible_with_same_seed(self):
        first = NKLandscape(7, 3, seed=123)
        second = NKLandscape(7, 3, seed=123)
        self.assertEqual(first.neighbours, second.neighbours)
        self.assertAlmostEqual(first.fitness("1010101"), second.fitness("1010101"))

    def test_k_zero_contributions_depend_only_on_own_locus(self):
        landscape = NKLandscape(5, 0, seed=4)
        self.assertTrue(all(len(neighbours) == 0 for neighbours in landscape.neighbours))
        self.assertEqual(len(landscape.contributions("00000")), 5)

    def test_validation(self):
        with self.assertRaises(ValueError):
            NKLandscape(4, 4)
        with self.assertRaises(ValueError):
            NKLandscape(4, -1)
        with self.assertRaises(ValueError):
            NKLandscape(4, 1).fitness("0123")

    def test_exhaustive_analysis_counts_all_genotypes(self):
        landscape = NKLandscape(5, 2, seed=9)
        result = analyse_exhaustive(landscape)
        self.assertEqual(result.genotype_count, 32)
        self.assertGreaterEqual(result.local_optima_count, 1)
        self.assertLessEqual(result.local_optima_count, 32)
        self.assertEqual(len(result.global_optimum), 5)


if __name__ == "__main__":
    unittest.main()
