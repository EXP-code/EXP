# This directory contains unit tests for `exp` and `pyEXP`

## TL;DR

The tests are enabled by default.  You make disable the tests by
including `-DENABLE_TESTS=off` in CMake.  We might want to flip the
default at a later date, but I don't see any reason to disable them
all.

Please run the tests from your build directory using the `make test`
or `ctest` command.  The `make test` will run all tests.

Build the test targets before running CTest. No installation is needed.
On Linux and macOS, CTest puts the build directories for EXP and the
bundled yaml-cpp ahead of installed libraries in the test environment.
This preserves your search paths for external dependencies. Running
`exp` or Python directly still uses your shell's library search path.

You may perform a specific test by name using the `ctest -R` option.
For example, the trivial execute test for `exp` can be performed as

```bash
ctest -R expExecuteTest
```

You can see the deatiled output from the test using the `ctest
--verbose` option.  For example,

```bash
ctest -V -R expExecuteTest
```

In addition, tests are also labeled as "quick" and "long".  Labeled
tests are run with the `ctest -L label` option.  Something like this
might be useful for GitHub CI.

## Spherical EVEN_M regression tests

These tests cover [issue #232](https://github.com/EXP-code/EXP/issues/232).
For a spherical expansion, `EVEN_M` should suppress odd orders while
preserving the coefficients and azimuthal angles of all even orders.

### CPU tests with CTest

From the build directory, run both quick tests with

```bash
ctest -R '^(pyexpEvenMTest|expEvenMTest)$' --output-on-failure
```

Both tests require NumPy and a build with `ENABLE_PYEXP=ON`.
The N-body test also requires `ENABLE_NBODY=ON` and uses the configured
MPI launcher. Neither test requires a GPU.

- [pyexpEvenMTest](Halo/even_m.py) compares `getFields` and `getAccel`
  for isolated harmonics against an expansion with odd orders zeroed
  explicitly.
- [expEvenMTest](Halo/even_m_nbody.py) pairs each particle with a copy
  rotated by 180 degrees about the z-axis. Odd orders cancel, so turning
  on `EVEN_M` should leave the initial accelerations and potentials
  unchanged while retaining contributions from orders such as m=2 and m=4.

### Manual CPU and GPU comparison

The [comparison script](Halo/compare_even_m_gpu.py) runs separately
from CTest. Use a CUDA-enabled N-body build, a visible GPU, Python 3
with NumPy, and MPI. From the repository root, run

```bash
python3 tests/Halo/compare_even_m_gpu.py --output even_m_results \
    mpirun -np 1 "$PWD/build/src/exp"
```

Adjust the executable path for your build. Use an absolute path because
each run starts in its own directory. Choose a new directory for
`--output` to keep the configurations, particles, logs, and snapshots,
or omit the option to discard them after the comparison.

The script runs the same 128 particles four times. It checks that EXP
reports CUDA initialization for the GPU runs and compares particles by
ID at time zero. Each row reports the maximum absolute differences in
`ax`, `ay`, `az`, and potential.

| Comparison | What it checks |
| --- | --- |
| CPU plain vs CPU even | CPU filtering of odd orders |
| GPU plain vs GPU even | GPU filtering of odd orders |
| CPU plain vs GPU plain | Agreement with filtering off |
| CPU even vs GPU even | Agreement with filtering on |

Expect four `PASS` rows. A failed comparison returns a nonzero exit
status. The script applies NumPy's `allclose` test to each particle
value using the first run in each row as the reference. The default
tolerances are `rtol=1e-5` and `atol=1e-8`. To override them, put
`--rtol` and `--atol` before `mpirun`. The ASCII snapshots have six
significant digits.

## Notes for developers

The `CMakeLists.txt` file is divided into three sections:
1. An N-body exp code section that is run if the `ENABLE_NBODY` flag is
   	set in CMake.  These tests, then, can run simulations and use
	stand-alone utilities from the `utils` directory structure.
2. A pyEXP section that is run if `ENABLE_PYEXP` is set in CMake.
3. A general section that is a placeholder for any tests that are not
   specific to a particular configuration.
4. Each test is labeled as "quick" and "long" for quick testing and
   long-running testing respectively.  Time in each label group is
   reported by the `make test` or `ctest` command.
5. We might need or want additional categories.  For example, we might
   want to have specific MPI tests or cases the require matplotlib
6. It would be better to stage tests that create files in a temporary
   directory and purge that at the end.  Any ideas on that?

The `pyEXP` section needs more detailed unit tests that exercise each
of the major `pyEXP` classes.  Many of these tests depend on existing
coefficients sets with matching configuration files.

The `EXP` section currently includes a simple IC generation and N-body
simulation workflow, ending with a sanity check.  Additional unit
tests might check some of the additional stand-alone tools and perhaps
more of the specific N-body features such as the `Cylindrical` or
`Cube` bases.

Please suggest and contribute tests as needed.
