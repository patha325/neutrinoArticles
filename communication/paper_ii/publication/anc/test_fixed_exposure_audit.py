import itertools
import unittest
from fixed_exposure_audit import compare, exact_frame_success
from neutrino_channel import crc8_atm


class ExposureAuditTests(unittest.TestCase):
    def test_exact_crc_average_matches_byte_enumeration(self):
        c0, c1 = 0.98, 0.72
        weights = [x.bit_count() + crc8_atm(bytes([x])).bit_count() for x in range(256)]
        brute = sum(c0 ** (16 - k) * c1 ** k for k in weights) / 256
        self.assertAlmostEqual(exact_frame_success(c0, c1, payload_bits=8), brute, 14)

    def test_equal_channel_has_closed_form(self):
        self.assertAlmostEqual(exact_frame_success(0.9, 0.9), 0.9 ** 48, 14)
        self.assertEqual(exact_frame_success(1.0, 1.0), 1.0)

    def test_aggregate_exposures_not_subdivision_determine_outcome(self):
        for s, b in itertools.product((1., 3., 5., 15.), (0., .05)):
            self.assertEqual(compare(s, b, 1)[2:], compare(s, b, 5)[2:])

    def test_exact_probabilities_match_independent_reported_intervals(self):
        for s, lo, hi in [(1., 1.471e-5, 4.720e-4), (3., .2925, .3089),
                          (5., .8489, .8616), (15., .999679, 1.)]:
            self.assertLessEqual(lo, compare(s, 0.0, 1)[-1])
            self.assertLessEqual(compare(s, 0.0, 1)[-1], hi)
