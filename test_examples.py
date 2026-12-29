import unittest
from fractions import Fraction
from complexes import (
    nerve_P,
    nerve_Q,
    nerve_D,
    missing_faces,
    expected_missing_faces_D,
    is_closed_pseudomanifold,
    vertices,
    link,
    bistellar_move,
)
from betti import bigraded_betti, total_betti, expected_betti_D, pair_multiplicities_P
from products import selected_products_D
from gale import rational_minima, table_rows, verify_table
from experimental import experimental_series


class Examples(unittest.TestCase):
    def test_base(self):
        labels = dict(zip("a0 a1 a2 b0 b1 c0 c1 x".split(), [4, 2, 1, 7, 8, 6, 5, 3]))
        self.assertEqual(
            nerve_P(0), {frozenset(labels[v] for v in f) for f in nerve_Q(4)}
        )

    def test_section3(self):
        for r in range(7):
            K = nerve_P(r)
            self.assertTrue(is_closed_pseudomanifold(K))
            self.assertEqual(len(vertices(K)), 8 + r)
            self.assertEqual(
                {f for f in missing_faces(K) if len(f) == 2},
                {frozenset([5, 6]), frozenset([7, 8])},
            )
            cycle = [7, 3, 4, 8] + ([1, *range(9, 8 + r)] if r else []) + [2]
            self.assertEqual(
                link(K, {8 + r if r else 1, 5}),
                {frozenset(edge) for edge in zip(cycle, cycle[1:] + cycle[:1])},
            )

    def test_middle_degree(self):
        self.assertEqual(pair_multiplicities_P(0), {5: 8, 6: 8})
        self.assertEqual(pair_multiplicities_P(2)[7], 106)

    def test_section4(self):
        for dims in [(2, 1, 1), (2, 1, 2), (3, 1, 1), (2, 2, 1), (3, 2, 1), (2, 2, 2)]:
            K = nerve_D(*dims)
            self.assertTrue(is_closed_pseudomanifold(K))
            self.assertEqual(missing_faces(K), expected_missing_faces_D(*dims))
            self.assertEqual(total_betti(bigraded_betti(K)), expected_betti_D(*dims))
        self.assertEqual(bigraded_betti(nerve_Q(4), "Q"), bigraded_betti(nerve_Q(4)))

    def test_products(self):
        self.assertEqual(
            list(selected_products_D(2, 1, 1).values()),
            [True, False, True, None, True, None, None, False],
        )
        self.assertEqual(
            list(selected_products_D(3, 2, 1).values()), [True] * 6 + [False] * 2
        )

    def test_exact_minima(self):
        e = Fraction(1, 10)
        for dims in [
            (2, 1, 1),
            (3, 1, 1),
            (2, 2, 1),
            (2, 1, 2),
            (3, 2, 2),
            (4, 3, 2),
            (3, 3, 3),
            (5, 2, 1),
            (2, 4, 3),
        ]:
            self.assertEqual(
                rational_minima(*dims, e), tuple(row[0] for row in table_rows(*dims, e))
            )

    def test_interval(self):
        for dims in [(2, 1, 1), (3, 2, 2)]:
            self.assertEqual(len(verify_table(*dims)), 6)

    def test_experimental(self):
        for n in range(2, 7):
            self.assertTrue(is_closed_pseudomanifold(experimental_series(n)))

    def test_rejections(self):
        with self.assertRaises(ValueError):
            nerve_D(1, 1, 1)
        with self.assertRaises(ValueError):
            bistellar_move(nerve_P(0), {1}, {2, 3})
        self.assertFalse(
            is_closed_pseudomanifold(
                {frozenset((i, i // 3 * 3 + (i + 1) % 3)) for i in range(6)}
            )
        )


if __name__ == "__main__":
    unittest.main()
