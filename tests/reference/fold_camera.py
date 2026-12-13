# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Independent ALEAGRN1 check for the small tokamak_camera_v1 fixture."""

import argparse
import json
import math
from pathlib import Path
import statistics
import struct


def fold(path, upper_fraction, emission):
    """Return detector names, rates and sampling errors for a fast neutron source."""
    if not 0 <= upper_fraction <= 1 or not math.isfinite(emission) or emission < 0:
        raise ValueError("Expected upper fraction in [0,1] and finite nonnegative emission")
    data = path.read_bytes()
    magic, t, r, n, p, samples, seed, length = struct.unpack_from("<8s7Q", data)
    if (magic, t, r, n, p, samples, seed) != (b"ALEAGRN1", 4, 75, 2, 1, 2, 9401):
        raise ValueError("Expected the two-sample camera regression fixture")
    offset = 64 + length
    stride = r * (n + p)
    rows = t * stride
    if len(data) != offset + 8 * (t * r + rows * (1 + samples) + 1):
        raise ValueError("Unexpected file length")
    checksum = 14695981039346656037
    for byte in data[:-8]:
        checksum = ((checksum ^ byte) * 1099511628211) % (1 << 64)
    if checksum != int.from_bytes(data[-8:], "little"):
        raise ValueError("Invalid checksum")
    metadata = json.loads(data[64:offset])
    if metadata["model"] != "tokamak_camera_v1" or metadata["groups"][0] != "fast":
        raise ValueError("Unexpected model or group order")
    volumes = struct.unpack_from(f"<{t*r}d", data, offset)
    values = struct.unpack_from(f"<{rows*(samples+1)}d", data, offset + 8*t*r)
    # Use integrated emission directly. Both half-tori have volume 3 pi² cm³.
    weights = (emission * (1 - upper_fraction), emission * upper_fraction)
    for i, detector in enumerate(metadata["detectors"]):
        if not all(math.isclose(v, 3 * math.pi**2) for v in volumes[i*r:i*r+2]):
            raise ValueError("Unexpected plasma volume")
        lower = i * stride
        upper = lower + n + p
        rates = []
        for k in range(1, samples + 1):
            rates.append(math.fsum(w * values[j + shift]
                                   for w, j in zip(weights, (lower, upper))
                                   for shift in (0, k * rows)))
        yield detector, statistics.mean(rates), statistics.stdev(rates) / math.sqrt(samples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("--upper", type=float, default=1, help="fraction emitted above z=0")
    parser.add_argument("--emission", type=float, default=1, help="fast neutrons per second")
    args = parser.parse_args()
    print("detector,counts_per_s,standard_error_per_s")
    for result in fold(args.matrix, args.upper, args.emission):
        print(*result, sep=",")
