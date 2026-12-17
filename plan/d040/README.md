# D040 coupled camera solver comparison

Use the D040 Python binding with NumPy. From the repository root run

```sh
ALEA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 \
  examples/python/camera_solver_benchmark.py \
  plan/d039d/p7.json plan/d039d/neutron_p11.json plan/d039d/photon_p11.json \
  /tmp/d040-camera --ray-count 16384 --sets 3 --seed 9401
```

The [recorded run](summary.json) uses the 75-region camera, 24 neutron
groups, 30 photon groups and 10⁶ source neutrons/s. Both solvers receive
the same P9 neutron, P4 photon and P0 prompt data. The benchmark alternates
which solver runs first. Each forward solve scores eight channels in a
fresh process, with identical chords within each pair. The stopping
tolerance is 10⁻¹³. Each rate must agree within 10⁻¹² counts/s plus
10⁻¹⁰ times the absolute Classic rate.

Classic stores 54 × 100 = 5400 doubles per region. Compact stores
24 × 100 + 30 × 25 = 3150. This saves 41.7% per angular field.
Both implementations still pad the transfer matrices to P9. Peak
resident memory includes the interpreter, input packages, geometry,
track storage and other arrays. Timing covers the call to
`pyalea.detector_response` and excludes Python input preparation.

## Forward benchmark

Linux, Intel Core i7-8550U, GCC 14.2, Python 3.11.2, one thread.
Times and whole-process peak resident sizes are medians over seeds
9401–9403. These figures describe this camera and machine.

| Metric | Classic | Compact |
|---|---:|---:|
| Bytes per angular field | 3,240,000 | 1,890,000 |
| Peak resident memory (MiB) | 58.64 | 51.63 |
| Forward solve (s) | 26.84 | 18.87 |
| Iterations for each seed | 48 | 48 |

The median of the three paired speedups was 1.42×. All 24 rates
matched exactly between solvers and against the [saved P4 rows](../d039d/photon/rates.csv)
for the same seeds, views and energy intervals.

## Combined forward and adjoint check

A separate run used seed 9401, 16384 chords, the upper broadband
photon detector and a closed interface around the two plasma regions.
The reference used the pre-D040 binding with zero-padded P9 arrays.
Classic and Compact reproduced every stored value in the direct and
scattered Green arrays, rates, contribution map, current, directional
crossings and multiplication output. All three runs took 48 forward and
47 adjoint iterations. The forward rate, volume-weighted Green fold and
net outward contribution across the interface each gave
0.940061161222 counts/s.

These checks test equivalence for the same discretized problem.
They do not quantify the error against continuous-energy transport.
