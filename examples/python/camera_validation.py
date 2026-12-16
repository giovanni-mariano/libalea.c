# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""D037 upper neutron camera benchmark. Maps are counts per million fast neutrons."""
from pathlib import Path
import json
import os
import subprocess
import sys
import time

import numpy as np
import pyalea
import camera_study as camera

SCALES = (0., 1., 10., 1000.)
LABELS = ("Transparent", "Baseline", "Strong", "Nearly black")
BASE = (2, 4, 48, 64)  # disk radius squared, disk azimuth, cosine, direction azimuth


def _detector(config, rule):
    return dict(config["detectors"][0], radial_bins=rule[0], disk_azimuths=rule[1],
                cosine_bins=rule[2], direction_azimuths=rule[3])


def _scatter(rays, samples):
    """The uniform source needs only the two half-tori. Retain the D034 metal mesh."""
    system, config = camera._example["camera"]()
    config["detectors"] = [_detector(config, BASE)]
    start = time.perf_counter()
    rates = []
    for i in range(samples):
        options = dict(config["options"], ray_count=rays, seed=9401+i)
        result = pyalea.detector_response(system, dict(config, mode="adjoint", options=options))
        rates.append([float(result[k][0, :2, 0].mean()*1e6) for k in ("direct", "scattered")])
    return dict(rays=rays, rates=rates, seconds=time.perf_counter()-start)


def _isolated(*args):
    # A fresh process makes the high-water mark comparable across runs.
    # The notebook can load a checkout build via sys.path alone.
    env = os.environ.copy()
    package = str(Path(pyalea.__file__).resolve().parent.parent)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (package, env.get("PYTHONPATH"))))
    out = subprocess.check_output([sys.executable, str(Path(__file__).resolve()), *map(str, args)],
                                  env=env)
    return json.loads(out)


def scattering_study():
    return [_isolated("scatter", rays, samples)
            for rays, samples in ((32768, 16), (131072, 8), (524288, 4))]


def _worker():
    if sys.argv[1] == "scatter":
        result = _scatter(*map(int, sys.argv[2:]))
    else:
        n, scale, *rule = sys.argv[2:]
        result = _direct(int(n), float(scale), tuple(map(int, rule)))
    result["peak_mib"] = _peak_memory()
    print(json.dumps(result))


def _peak_memory():
    # On Linux ru_maxrss may include the parent kernel's RSS before exec.
    # VmHWM is specific to the current address space.
    if sys.platform.startswith("linux"):
        try:
            for line in Path("/proc/self/status").read_text().splitlines():
                if line.startswith("VmHWM:"):
                    return int(line.split()[1])/1024
        except OSError:
            pass
        return None
    if sys.platform == "darwin":
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20
    return None


def _paths(x, y, z, dy, dz):
    """Independent point-to-disk integral for the upper aperture.

    Parameterize the line by horizontal distance from the detector. Every
    accepted ray stays inside the transverse block bounds over both slabs.
    Subtract intersections with each circular bore analytically.
    """
    dx = 6.7-x
    a, b = (y-dy)/dx, (z-dz)/dx
    c = a*a + b*b
    mu = 1/np.sqrt(1+c)
    # Projected disk area divided by 4 pi times distance squared.
    raw = 1e6 * .13**2/4 * mu**3/dx**2 * (mu >= .965) * (dx/mu <= 11)
    paths = []
    for lo, hi in ((.2, 1.7), (1.7, 2.2)):
        length = hi-lo
        for height in (.45, -.45):
            p = a*dy + b*(dz-height)
            q = dy**2 + (dz-height)**2 - .29**2
            root = np.sqrt(np.maximum(0, p*p-c*q))
            denom = np.where(c == 0, 1., c)
            chord = np.maximum(0, np.minimum(hi, (-p+root)/denom)
                               - np.maximum(lo, (-p-root)/denom))
            length = length - np.where(c == 0, (hi-lo)*(q <= 0), chord)
        paths.append(np.maximum(0, length)/mu)
    return raw, paths[0], paths[1]


def _signals(x, y, z, dy, dz):
    raw, block, panel = _paths(x, y, z, dy, dz)
    tau = 1.35*block + .8*panel
    for scale in SCALES:
        yield raw*np.exp(-scale*tau)
    yield raw*(tau == 0)  # perfect visibility through both slabs
    yield raw*np.exp(-tau)*(block > 0)  # baseline crossing the collimator metal


def reference(power=20, repeats=4):
    """Scrambled Sobol integration from source to detector, independent of ALEA rays.

    Each scramble samples the plasma cross-section uniformly in area and
    the toroidal angle uniformly. Weight by R/3 for the toroidal Jacobian.
    Return per-bin contributions to the uniform-source rate on a 40×40 grid.
    """
    from scipy.stats import qmc
    result = np.zeros((repeats, len(SCALES)+2, 40, 40))
    for seed, sample in enumerate(result):
        sampler = qmc.Sobol(5, scramble=True, seed=3700+seed)
        chunk = min(power, 16)
        for _ in range(2**(power-chunk)):
            u, v, t, a, b = sampler.random(2**chunk).T
            r = 3 + np.sqrt(u)*np.cos(2*np.pi*v)
            z = np.sqrt(u)*np.sin(2*np.pi*v)
            x, y = r*np.cos(2*np.pi*t), r*np.sin(2*np.pi*t)
            dy = .13*np.sqrt(a)*np.sin(2*np.pi*b)
            dz = .45+.13*np.sqrt(a)*np.cos(2*np.pi*b)
            index = ((z+1)*20).astype(int)*40 + ((r-2)*20).astype(int)
            for target, signal in zip(sample, _signals(x, y, z, dy, dz)):
                target.flat[:] += np.bincount(index, weights=signal*r/3, minlength=1600)
    return result / 2**power


def _disk(disk_points):
    i = np.arange(disk_points)+.5
    radius = .13*np.sqrt(i/disk_points)
    angle = np.pi*(3-np.sqrt(5))*i
    return radius*np.sin(angle), .45+radius*np.cos(angle)


def facing_plane(n=101, disk_points=512):
    """Point-source response on y=0, positive x, averaged over the detector disk."""
    x = np.linspace(2, 4, n)
    z = np.linspace(-1, 1, n)
    dy, dz = _disk(disk_points)
    maps = np.full((len(SCALES)+2, n, n), np.nan)
    for col, pos in enumerate(x):
        inside = (pos-3)**2+z**2 <= 1+1e-14
        for target, signal in zip(maps, _signals(pos, 0, z[inside, None], dy, dz)):
            target[inside, col] = signal.mean(axis=1)
    return x, z, maps


def _direct(n, scale, rule):
    edges, heights, volume = camera._plasma_volume_grid(n)
    system, config = camera._example["camera"]((edges, heights, volume))
    config["detectors"] = [_detector(config, rule)]
    config["materials"] = [camera._example["material"]([sigma*scale, 0., 0.], 0., 0.)
                           for sigma in (.8, 1.35)]
    start = time.perf_counter()
    direct = pyalea.direct_green(system, config)
    duration = time.perf_counter()-start
    values = np.zeros_like(volume)
    values[volume > 0] = direct[0, :np.count_nonzero(volume), 0]*1e6
    return dict(n=n, scale=scale, rule=rule, seconds=duration, values=values.tolist())


def direct_study():
    """Vary one discretization parameter at a time around the D036 baseline."""
    settings = [(10, scale, BASE) for scale in SCALES]
    settings += [(n, 1., BASE) for n in (20, 40)]
    settings += [(10, 1., (2, 4, m, 2*m)) for m in (16, 32, 64)]
    settings += [(10, 1., (m, 2*m, 48, 64)) for m in (4, 8)]
    settings += [(40, 1., (2, 4, m, 2*m)) for m in (64, 128)]
    return [_isolated("direct", n, scale, *rule) for n, scale, rule in settings]


def vertical_scan(disk_points=1024):
    """Scan virtual point emitters beyond the plasma to bracket both half maxima."""
    z = np.linspace(-1., 1.9, 581)
    dy, dz = _disk(disk_points)
    profiles = np.stack([signal.mean(axis=1) for signal in _signals(3., 0., z[:, None], dy, dz)])
    return z, profiles


def interval(z, values, fraction=.5):
    """Linearly interpolate the left and right threshold crossings."""
    level = fraction*values.max()
    edges, = np.where(np.diff(values >= level))
    if len(edges) != 2 or values[0] >= level or values[-1] >= level:
        raise ValueError("scan must bracket one peak at the requested level")
    return z[edges] + (z[edges+1]-z[edges])*(level-values[edges])/(values[edges+1]-values[edges])


def compare(run, ref):
    """Calculate volume-weighted relative L2 errors and the reference sampling SE."""
    n = run["n"]
    i = SCALES.index(run["scale"])
    volume = camera._plasma_volume_grid(n)[2]
    weight = volume/volume.sum()
    folded = ref[:, i].reshape(len(ref), n, 40//n, n, 40//n).sum(axis=(2, 4))
    signals = np.divide(folded, weight, out=np.zeros_like(folded), where=weight > 0)
    expected = signals.mean(axis=0)
    se = signals.std(axis=0, ddof=1)/np.sqrt(len(ref))
    values = np.asarray(run["values"])
    error = values-expected

    def norm(a):
        return np.sqrt(np.sum(weight*a**2)/np.sum(weight*expected**2))

    return dict(reference=expected, error=error, relative=norm(error), noise=norm(se),
                rate=np.sum(weight*values), reference_rate=np.sum(weight*expected))


def response_metrics(run):
    """Uniform half-source cross-talk and a vertically translated Gaussian."""
    r, z, v = camera._plasma_volume_grid(run["n"])
    r, z = np.meshgrid((r[1:]+r[:-1])/2, (z[1:]+z[:-1])/2)
    counts = v*np.asarray(run["values"])
    cross_talk = counts[z < 0].sum()/counts[z > 0].sum()

    def rate(shift):
        profile = np.exp(-((r-3.)**2 + (z-shift)**2)/(2*.25**2))
        return (counts*profile).sum()/(v*profile).sum()

    return cross_talk, rate(0), (rate(.1)-rate(-.1))/.2


if __name__ == "__main__":
    _worker()
