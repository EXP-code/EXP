"""Manual CPU/CUDA comparison for issue #232. Not registered with CTest.

From the repository root, using a CUDA-enabled build and one visible GPU:

    python3 tests/Halo/compare_even_m_gpu.py mpirun -np 1 "$PWD/build/src/exp"

Use an absolute EXP path because each run has its own working directory.
"""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from even_m_nbody import paired_halo, run


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rtol", type=float, default=1e-5)
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument("--output", type=Path, help="keep runs in a new directory")
    parser.add_argument("command", nargs=argparse.REMAINDER, help="MPI launcher and EXP path")
    args = parser.parse_args()
    if not args.command:
        parser.error("supply the MPI launcher and EXP path")
    if not all(np.isfinite(t) and t >= 0 for t in (args.rtol, args.atol)):
        parser.error("tolerances must be finite and nonnegative")

    particles = paired_halo()
    results = {}
    with TemporaryDirectory() as tmp:
        root = args.output or Path(tmp)
        if args.output:
            root.mkdir(parents=True)
        for device in ("cpu", "gpu"):
            for mode in ("plain", "even"):
                name = f"{device}-{mode}"
                print(f"Running {name}", flush=True)
                results[name] = run(root / name, str(mode == "even").lower(),
                                    particles, args.command, cuda=device == "gpu")

    if not np.any(results["cpu-plain"][:, :3]):
        raise ValueError("Expected nonzero initial accelerations")
    print(f"Max absolute differences at t=0 (rtol={args.rtol:g}, atol={args.atol:g})")
    print(f"{'comparison':25} {'ax':>11} {'ay':>11} {'az':>11} {'potential':>11}")
    failed = False
    for reference, trial in [("cpu-plain", "cpu-even"), ("gpu-plain", "gpu-even"),
                             ("cpu-plain", "gpu-plain"), ("cpu-even", "gpu-even")]:
        a, b = results[reference], results[trial]
        delta = np.abs(b - a)
        passed = np.allclose(b, a, rtol=args.rtol, atol=args.atol)
        failed |= not passed
        label = f"{reference} vs {trial}"
        print(f"{label:25}", *(f"{v:11.4g}" for v in delta.max(axis=0)),
              "PASS" if passed else "FAIL")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
