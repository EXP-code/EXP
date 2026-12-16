"""Compare spherical forces with and without EVEN_M on a half-turn symmetric halo."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


def run(directory, even, particles):
    directory.mkdir()
    np.savetxt(directory / "halo.bods", particles, comments="",
               header=f"{len(particles)} 0 0")
    model = Path(__file__).resolve().with_name("SLGridSph.model")
    (directory / "config.yml").write_text(f"""
Global:
  nthrds: 1
  dtime: 0.001
  runtag: even
  nsteps: 1
  multistep: 0
  cuda: off
Components:
  - name: halo
    parameters: {{nlevel: 1, indexing: true}}
    bodyfile: halo.bods
    force:
      id: sphereSL
      parameters:
        numr: 400
        rmin: 0.0001
        rmax: 1.95
        Lmax: 4
        nmax: 4
        rmapping: 0.0667
        EVEN_M: {even}
        modelname: "{model}"
        cachename: halo.cache
Output:
  - id: outascii
    parameters: {{nint: 1, name: halo, accel: true}}
""")
    subprocess.run([*sys.argv[1:], "config.yml"], cwd=directory, check=True)
    output = np.loadtxt(directory / "OUTASC.even.00000", skiprows=2)
    if output.shape != (len(particles), 13):
        raise ValueError(f"Unexpected particle output shape {output.shape}")
    return output[output[:, 0].argsort(), 8:12]  # acceleration and potential


if __name__ == "__main__":
    # Rotation by pi cancels odd orders while retaining non-axisymmetric forces.
    positions = np.random.default_rng(232).normal(scale=0.1, size=(64, 3))
    paired = np.vstack([positions, positions * [-1, -1, 1]])
    particles = np.column_stack([np.full(128, 1 / 128), paired, np.zeros_like(paired)])
    with TemporaryDirectory() as tmp:
        plain = run(Path(tmp) / "plain", "false", particles)
        even = run(Path(tmp) / "even", "true", particles)
        if not np.any(plain[:, :3]):
            raise ValueError("Expected nonzero initial accelerations")
        # OutAscii writes six significant digits.
        np.testing.assert_allclose(even, plain, rtol=1e-5, atol=1e-10, equal_nan=False)
