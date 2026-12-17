import unittest
from dataclasses import replace
from itertools import product
from random import Random

from binary_phase_distance import certify, minimum_distance, readings, verify


def true_distance(n, rows, pin):
    ref = readings((1,)*n, rows)
    distances = []
    for signs in product((-1, 1), repeat=n):
        if signs[pin] != 1 or signs == (1,)*n:
            continue
        distances.append(sum(a != b for a, b in zip(ref, readings(signs, rows))))
    return min(distances)


class PhaseTests(unittest.TestCase):
    def test_readings_and_parallel_edges(self):
        rows = [(0, 1)]*3 + [(0, 0), (1, None), (None, None), (None, 0)]
        self.assertEqual(readings((1, -1), rows), (0, 0, 0, 2, 1, 0, 1))
        d = minimum_distance(2, iter(rows))
        self.assertEqual((d.value, d.flipped), (3, (1,)))
        d1 = minimum_distance(2, iter(rows), 1)
        self.assertEqual((d1.value, d1.flipped), (3, (0,)))

    def test_disconnected_and_certificate(self):
        rows = [(0, 1), (2, 3)]
        d = certify(4, rows, 1)
        self.assertEqual(d.distance.value, 0)
        self.assertTrue(verify(4, rows, d, 1))
        self.assertFalse(verify(4, rows, replace(d, flows=d.flows[:-1]), 1))

    def test_corruption(self):
        rows = [(0, 1), (0, 1), (1, 2), (2, 0)]
        d = certify(3, rows)
        self.assertEqual(d.distance.value, 2)
        self.assertTrue(verify(3, rows, d))
        self.assertFalse(verify(3, rows, replace(d, distance=replace(d.distance, value=3))))
        self.assertFalse(verify(3, rows, replace(d, flows=((1, ((0, 1, 3),)),) + d.flows[1:])))
        self.assertFalse(verify(3, rows, replace(d, flows=d.flows[0:1] * 2)))
        self.assertFalse(verify(3, rows, replace(d, flows=((1, ((0, 2, 1),)),) + d.flows[1:])))

    def test_all_pairs_match_cut(self):
        rows = [(0, 1), (0, 2), (2, 1), (2, 1), (1, None), (None, None)]
        words = [readings((1, a, b), rows) for a, b in product((-1, 1), repeat=2)]
        self.assertEqual(min(sum(a != b for a, b in zip(x, y))
                             for i, x in enumerate(words) for y in words[i+1:]),
                         minimum_distance(3, rows).value)

    def test_small_exhaustive_differential(self):
        random = Random(753)
        for n in range(2, 8):
            options = list(range(n)) + [None]
            for _ in range(60):
                rows = [(random.choice(options), random.choice(options))
                        for __ in range(random.randrange(0, 35))]
                pin = random.randrange(n)
                c = certify(n, iter(rows), pin)
                self.assertEqual(c.distance.value, true_distance(n, rows, pin))
                self.assertTrue(verify(n, iter(rows), c, pin))

    def test_invalid(self):
        for args in ((1, []), (4, [(0, -1)]), (4, [(None, 4)]), (4, [(True, 3)])):
            with self.assertRaises(ValueError):
                minimum_distance(*args)
        with self.assertRaises(ValueError):
            readings((1, 0), [(0, 1)])


if __name__ == '__main__':
    unittest.main()
