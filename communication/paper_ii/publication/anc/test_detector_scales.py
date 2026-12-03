import math
import unittest
from derive_detector_scales import derive_scales


class DetectorScaleAudit(unittest.TestCase):
    def test_exact_unit_conversion_and_exposure(self):
        y = 2.5592090341270623e-18
        s = derive_scales(y, 1.1e21, 120)
        self.assertAlmostEqual(s["selected_events_per_nominal_year_40kt"], 2815.12993754)
        self.assertAlmostEqual(s["ON_slot_hours_at_s_1"], 3.113888237664)
        self.assertTrue(math.isclose(s["five_slot_frame_hours_at_s_1"], s["one_slot_frame_hours_at_s_1"] * 5, rel_tol=1e-14))
        self.assertTrue(math.isclose(s["OOK_J_per_raw_bit_at_q_0p1"], 7.5125241243e8, rel_tol=1e-10))

    def test_increasing_yield_rescales_time_and_energy_only(self):
        a = derive_scales(2e-18, 1.1e21, 120)
        b = derive_scales(4e-18, 1.1e21, 120)
        self.assertEqual(a["one_slot_frame_hours_at_s_1"] / 2, b["one_slot_frame_hours_at_s_1"])
        self.assertEqual(a["PPM_8_J_per_raw_bit_at_q_0p1"] / 2, b["PPM_8_J_per_raw_bit_at_q_0p1"])
        self.assertEqual(a["selected_events_per_nominal_year_40kt"] * 2, b["selected_events_per_nominal_year_40kt"])

    def test_nonpositive_parameters_rejected(self):
        with self.assertRaises(ValueError):
            derive_scales(0, 1.1e21, 120)
