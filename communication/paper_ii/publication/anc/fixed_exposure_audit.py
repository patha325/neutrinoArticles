"""Exact CRC-framed OOK success at fixed summed exposure; no new dependencies."""
import argparse
import csv
from pathlib import Path
import numpy as np
from neutrino_channel import ook_error_probabilities


def crc_advance(crc, bit):
    return ((crc << 1) & 0xFF) ^ (0x07 if (crc >> 7) ^ bit else 0)


def exact_frame_success(c0, c1, payload_bits=40):
    """Average correct frame probability for uniform payload and a zero-init CRC-8."""
    states = np.zeros(256)
    states[0] = 1.0
    for _ in range(payload_bits):
        nxt = np.zeros(256)
        for crc, mass in enumerate(states):
            nxt[crc_advance(crc, 0)] += mass * c0 / 2
            nxt[crc_advance(crc, 1)] += mass * c1 / 2
        states = nxt
    return sum(mass * c0 ** (8 - crc.bit_count()) * c1 ** crc.bit_count()
               for crc, mass in enumerate(states))


def compare(total_signal, total_background, repeats):
    s, b = total_signal / repeats, total_background / repeats
    f, m, ber = ook_error_probabilities(s * repeats, b * repeats)
    return s, b, ber, exact_frame_success(1 - f, 1 - m)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    with args.out.open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['signal_per_combined_on_bit', 'background_per_combined_bit',
                         'repeats', 'signal_per_on_slot', 'background_per_slot',
                         'bit_error_probability', 'correct_frame_probability'])
        for s in (1.0, 3.0, 5.0, 15.0):
            for b in (0.0, 0.05):
                for r in (1, 5):
                    writer.writerow([s, b, r, *compare(s, b, r)])


if __name__ == '__main__':
    main()
