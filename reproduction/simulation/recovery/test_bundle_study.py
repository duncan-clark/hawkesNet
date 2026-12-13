"""Small independent checks for the Section 6.1 comparisons."""
import unittest

import numpy as np

from bundle_study import edge_changes, path_means, spread, summarise, timing_objective


class BundleStudyTest(unittest.TestCase):
    def test_mixed_edits_and_capped_delays(self):
        # Anchor 0 swaps neighbour 1 for 3 and then deletes edge 0--3.
        # Vertex 3 was born at the first update. Only the three edits count.
        path = dict(initial_degree=[2, 1, 1, 0], sources=[0, 0], trigger_degree=[2, 1],
                    cp=[0, 3, 5], cu=[1, 3, 0, 3, 0], degree=[0, 1, 2, 0, 1],
                    ya=[[1], [0]], yd=[[1], [1]])
        path = {k: np.array(v) for k, v in path.items()}
        counts, signs = edge_changes(path)
        np.testing.assert_array_equal(counts, [2, 1])
        np.testing.assert_array_equal(signs, [-1, 1, -1])

        # The addition is drawn first and takes the degree to three.
        times, z = spread(np.array([.95, .99]), 1., path["trigger_degree"], counts,
                          signs, np.array([.75, .25, .5]), .1)
        np.testing.assert_allclose(times, [.96, .98, .995])
        np.testing.assert_array_equal(z, [1, 0, 0])

        path["yd"][1, 0] = 0
        with self.assertRaises(ValueError):
            edge_changes(path)

    def test_next_update_means(self):
        stats = path_means(np.array([1., 3., 4., 8.]), np.array([8, 1, 2, 5]),
                           np.array([0, 1, 0, 1]))
        self.assertEqual((stats["wait0"], stats["wait1"]), (3., 1.))
        self.assertEqual((stats["next_size0"], stats["next_size1"]), (3., 2.))

    def test_likelihood_and_gradient_against_direct_sum(self):
        t = np.array([.1, .115, .25, .98])
        counts = np.array([2, 1, 3, 1])
        z = np.array([0., 1., 0., 1.])
        objective = timing_objective(t, counts, z, 1.)

        def direct(x):
            mu = np.exp(x[0])
            jumps = counts * np.exp(x[-1] * z)
            intensity = np.full(len(t), mu)
            integral = mu
            for height, rate in np.exp(x[1:-1]).reshape(-1, 2):
                integral += np.sum(jumps * height / rate * (1 - np.exp(-rate * (1 - t))))
                for i, time in enumerate(t):
                    past = t < time
                    intensity[i] += np.sum(height * jumps[past] * np.exp(-rate * (time - t[past])))
            return integral - np.sum(counts * np.log(intensity))

        for components in ([2., .3, 1.1], [2., .3, 1.1, 10., 50.]):
            x = np.r_[np.log(components), .4]
            value, gradient = objective(x)
            self.assertAlmostEqual(value, direct(x), places=10)
            differences = [(direct(x + d) - direct(x - d)) / 2e-5 for d in np.eye(len(x)) * 1e-5]
            np.testing.assert_allclose(gradient, differences, atol=1e-7)

    def test_wald_denominator_and_sensitivity(self):
        fits = [
            dict(analysis="tied", limit=3, gamma=3., gamma_bound=1, interior=0, reject=1, wald=None),
            dict(analysis="tied", limit=3, gamma=1., gamma_bound=0, interior=1, reject=1, wald=0),
            dict(analysis="tied", limit=8, gamma=4., gamma_bound=0, interior=1, reject=1, wald=1),
        ]
        self.assertEqual(summarise(fits), [dict(
            analysis="tied", paths=2, median_gamma=2., on_bound=1, lr_rejections=2,
            wald_rejections=0, wald_available=1, lr_interior=1,
        )])


if __name__ == "__main__":
    unittest.main()
