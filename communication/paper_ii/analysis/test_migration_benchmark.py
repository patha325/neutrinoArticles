from pathlib import Path
import tempfile
import unittest

import numpy as np

from migration_benchmark import fold_response, grid, read_matrix
from neutrino_channel import GLOBES_FILE, parse_reco_efficiency


class MigrationTests(unittest.TestCase):
    def test_public_grid_matches_efficiency_axis(self):
        config = GLOBES_FILE.read_text()
        true = grid(config, "sampling_stepsize", "sampling_min", "sampling_max")
        reco = grid(config, "binsize", "emin", "emax")
        centers, _ = parse_reco_efficiency()
        self.assertEqual((len(reco) - 1, len(true) - 1), (80, 99))
        np.testing.assert_allclose(centers, (reco[:-1] + reco[1:]) / 2)

    def test_non_square_orientation_and_efficiency_after_smearing(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "matrix.txt"
            p.write_text("energy(#dis_numu_sig)< @energy = {0,1,1,0.2}:{1,2,0.8,0.5}; >")
            matrix = read_matrix(p, 2, 3)
        np.testing.assert_allclose(matrix, [[1, 0.2, 0], [0, 0.8, 0.5]])
        np.testing.assert_allclose(fold_response(matrix, [0.5, 0.25], [2, 4, 8]), [1.4, 1.8])

    def test_unreconstructed_counts_are_not_renormalized(self):
        np.testing.assert_allclose(fold_response(np.array([[0.5]]), [0.8], [2]), [0.8])

    def test_invalid_probability_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "matrix.txt"
            p.write_text("energy(#dis_numu_sig)< @energy = {0,0,0.7}:{0,0,0.4}; >")
            with self.assertRaisesRegex(ValueError, "exceeds one"):
                read_matrix(p, 2, 1)
