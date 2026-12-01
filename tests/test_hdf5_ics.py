#!/usr/bin/env python3
"""Exercise EXP's IC generators and evolved-halo readers in a scratch directory."""

import argparse
from pathlib import Path
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np


PHASE_SPACE = ("m", "x", "y", "z", "u", "v", "w")
TEST_ORIGIN = np.array([0.125, -0.25, 0.5, -0.375, 0.25, 0.125])
ORIGIN_OPTIONS = tuple(option for axis, value in zip(PHASE_SPACE[1:], TEST_ORIGIN)
                       for option in (f"--{axis.upper()}0", str(value)))
CASES = ("slabics", "cubeics", "gensph", "zangics", "gendisk", "gendisk2d", "gendisk-gas")


# (compression, compression_opts, shuffle) as h5py reports them for each
# HDF5 filter ID written by EXP::ParticleHDF5
FILTER_PROPS = {1: ("gzip", 5, True), 2: (None, None, True), 3: (None, None, False),
                4: ("szip", ("nn", 16), False)}


def expected_filter(log, requested=1, count=None):
    """Filter properties for a file written by the run that produced log.

    A generator that cannot use the requested filter (e.g. no SZIP encoder)
    warns "using filter N ... instead" and writes with filter N.  SZIP is
    skipped for datasets shorter than its 16-element block.
    """
    match = re.search(r"using filter (\d+) ", log.read_text())
    used = int(match.group(1)) if match else requested
    if used == 4 and count is not None and count < 16:
        return (None, None, False)
    return FILTER_PROPS[used]


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def read_hdf5(path, count, *, float_bytes=4, aux_ints=0, aux_floats=0,
              mass=None, compression=("gzip", 5, True)):
    with h5py.File(path, "r") as file:
        for key, expected in (("num_particles", count), ("num_aux_ints", aux_ints),
                              ("num_aux_floats", aux_floats)):
            require(file.attrs[key] == expected, f"{path}: incorrect {key}")
        group = file["particles"]
        ints = tuple(f"aux_int_{i}" for i in range(aux_ints))
        floats = tuple(f"aux_float_{i}" for i in range(aux_floats))
        fields = PHASE_SPACE + ints + floats
        require(set(group) == set(fields), f"{path}: incorrect datasets")
        for name in fields:
            dataset = group[name]
            require(dataset.shape == (count,), f"{path}: incorrect shape for {name}")
            kind, size = ("i", 4) if name in ints else ("f", float_bytes)
            require((dataset.dtype.kind, dataset.dtype.itemsize) == (kind, size),
                    f"{path}: incorrect type for {name}")
            require(np.isfinite(dataset[:]).all(), f"{path}: non-finite values in {name}")
            require((dataset.compression, dataset.compression_opts, dataset.shuffle) == compression,
                    f"{path}: incorrect compression properties for {name}")
        for name in ints + floats:
            require(np.count_nonzero(group[name][:]) == 0, f"{path}: {name} should be zero")
        values = np.column_stack([group[name][:] for name in PHASE_SPACE])
    if mass is not None:
        np.testing.assert_allclose(values[:, 0].sum(dtype=np.float64), mass, rtol=3e-4,
                                   err_msg=f"{path}: incorrect total mass")
    return values


def particle_center(values):
    return np.average(values[:, 1:], weights=values[:, 0], axis=0)


def check_center(values, label):
    np.testing.assert_allclose(particle_center(values), TEST_ORIGIN, rtol=0, atol=1e-11,
                               err_msg=f"{label}: incorrect position or velocity center")


def read_ascii(path, count):
    with path.open() as file:
        header = tuple(int(value) for value in file.readline().split())
        require(header == (count, 0, 0), f"{path}: incorrect ASCII header {header}")
        particles = np.loadtxt(file, ndmin=2)
    require(particles.shape == (count, 7), f"{path}: incorrect ASCII particle shape")
    return particles


def paired_slab(run, path, _model):
    common = ("--seed", "17", "--model", "Sech2mu", "--Lx", "2", "--Ly", "3")
    log = run(*common, "--number", "15", "--outfile", "paired")
    paired = read_hdf5(path / "paired.h5", 16, mass=1, compression=expected_filter(log))
    np.testing.assert_allclose(paired[::2, 1:] + paired[1::2, 1:],
                               np.tile([2, 3, 0, 0, 0, 0], (8, 1)), atol=1e-6)
    run(*common, "--number", "15", "--ascii", "--outfile", "paired.txt")
    np.testing.assert_allclose(read_ascii(path / "paired.txt", 16), paired,
                               rtol=2e-6, atol=1e-8)
    log = run(*common, "--number", "15", "--no-paired", "--double",
              "--nauxint", "1", "--nauxfloat", "2", "--filter", "2", "--outfile", "single")
    single = read_hdf5(path / "single.h5", 15, float_bytes=8, aux_ints=1, aux_floats=2,
                       mass=1, compression=expected_filter(log, 2))
    require(not np.allclose(single[0, 1:] + single[1, 1:], [2, 3, 0, 0, 0, 0]),
            "slabics --no-paired still generated reflected partners")


def cube(run, path, _model):
    common = ("--number", "16", "--seed", "17", "--zerovel")
    log = run(*common, "--file", "cube")
    values = read_hdf5(path / "cube.h5", 16, mass=1, compression=expected_filter(log))
    require(((values[:, 1:4] >= 0) & (values[:, 1:4] <= 1)).all(),
            "cubeics positions are outside the unit cube")
    run(*common, "--ascii", "--file", "cube.txt")
    np.testing.assert_allclose(read_ascii(path / "cube.txt", 16), values, rtol=2e-6, atol=1e-8)
    # HDF5 registered filter IDs: 2 = SHUFFLE only, 3 = FLETCHER32, 4 = SZIP.
    # SZIP encoding is missing from many HDF5 builds; cubeics then falls
    # back to GZIP, and expected_filter() reads that from the run log.
    for fid, count in ((2, 16), (3, 16), (4, 16), (4, 8)):
        name = f"cube_f{fid}_n{count}"
        log = run("--number", str(count), "--seed", "17", "--zerovel",
                  "--filter", str(fid), "--file", name)
        expected = expected_filter(log, fid, count)
        require(fid == 4 or "using filter" not in log.read_text(),
                f"{name}: unexpected filter fallback")
        result = read_hdf5(path / f"{name}.h5", count, mass=1, compression=expected)
        with h5py.File(path / f"{name}.h5", "r") as file:
            require(file["particles/x"].fletcher32 == (fid == 3),
                    f"{name}: incorrect fletcher32 setting")
        if count == 16:
            np.testing.assert_allclose(result, values)

def sphere(run, path, model):
    common = ("-N", "16", "-i", str(model), "--NUMG", "100", "--SEED", "17",
              "--zeropos", "--zerovel", *ORIGIN_OPTIONS)
    log = run(*common, "--double", "--NI", "1", "--ND", "2", "-o", "sphere")
    values = read_hdf5(path / "sphere.h5", 16, float_bytes=8, aux_ints=1, aux_floats=2,
                       mass=1.008, compression=expected_filter(log))
    check_center(values, "gensph")
    run(*common, "--ascii", "-o", "sphere.txt")
    np.testing.assert_allclose(read_ascii(path / "sphere.txt", 16), values,
                               rtol=2e-6, atol=1e-8)


def zang(run, path, _model):
    common = ("--number", "16", "--seed", "17")
    log = run(*common, "--NI", "1", "--ND", "2", "--file", "zang")
    values = read_hdf5(path / "zang.h5", 16, aux_ints=1, aux_floats=2,
                       compression=expected_filter(log))
    run(*common, "--ascii", "--file", "zang.txt")
    np.testing.assert_allclose(read_ascii(path / "zang.txt", 16), values,
                               rtol=6e-6, atol=1e-8)


def disk(run, path, model, *, planar=False, gas=False):
    count = 10_000
    common = ("--nhalo", str(count), "--ndisk", str(count), "--SEED", "17",
              "--NUMX", "128", "--NUMY", "64", "--PNUM", "0", "--MMAX", "2",
              "--cachefile", "basis.cache", "--halofile1", str(model), "--double",
              "--LMAX", "4", "--NMAXH", "4", "--NMAXD", "4", "--NUMR", "1000")
    if planar:
        common += ("--TNUM", "40", "--RMIN", "3.333e-05")
    else:
        common += ("--ignore", "--TNUM", "32", "--LMAXFID", "8", "--NMAXFID", "12",
                   "--H5compress", "5", "--H5shuffle=true")

    if gas:
        gas_options = ("--ngas", "16", "--ngparam", "2", "--gas_mass", "0.01")
        log = run(*common, *gas_options, "--hbods", "halo", "--dbods", "disk", "--gbods", "gas")
        base = read_hdf5(path / "gas.h5", 16, float_bytes=8, aux_floats=2, mass=0.01,
                         compression=expected_filter(log))
        log = run(*common, *gas_options, *ORIGIN_OPTIONS,
                  "--hbods", "shifted-halo", "--dbods", "shifted-disk", "--gbods", "shifted-gas")
        shifted = read_hdf5(path / "shifted-gas.h5", 16, float_bytes=8, aux_floats=2, mass=0.01,
                            compression=expected_filter(log))
        np.testing.assert_allclose(shifted[:, 0], base[:, 0], rtol=0, atol=0)
        np.testing.assert_allclose(shifted[:, 1:] - base[:, 1:],
                                   np.broadcast_to(TEST_ORIGIN, shifted[:, 1:].shape),
                                   rtol=0, atol=1e-11)
        for triple in particle_center(base).reshape(2, 3):
            require(not np.allclose(triple, 0, rtol=0, atol=1e-8),
                    "gendisk gas was forced to have a zero position or velocity center")
        return

    log = run(*common, *ORIGIN_OPTIONS, "--hbods", "halo", "--dbods", "disk")
    expected = expected_filter(log)
    halo = read_hdf5(path / "halo.h5", count, float_bytes=8, mass=1.0079, compression=expected)
    check_center(halo, "generated halo")
    check_center(read_hdf5(path / "disk.h5", count, float_bytes=8, mass=0.05,
                           compression=expected), "generated disk")
    # The basis cache asks for GZIP via --H5compress; skip the check in
    # the unlikely case that this HDF5 has no GZIP (particles fell back
    # to shuffle only)
    if not planar and expected[0] == "gzip":
        with h5py.File(path / "basis.cache", "r") as cache:
            dataset = cache["Cosine/0/0/potC"]
            require(dataset.compression == "gzip" and dataset.compression_opts == 5
                    and dataset.shuffle, "gendisk basis cache ignored compression settings")

    # Evolved-halo input is in the model frame. Undo the output shift,
    # then feed identical coordinates to both native readers.
    halo[:, 1:] -= TEST_ORIGIN
    local_halo = path / "local-halo.h5"
    shutil.copyfile(path / "halo.h5", local_halo)
    with h5py.File(local_halo, "r+") as file:
        for i, name in enumerate(PHASE_SPACE[1:], 1):
            file["particles"][name][:] = halo[:, i]
    np.savetxt(path / "halo.txt", halo, fmt="%.17g", header=f"{count} 0 0", comments="")

    # A complete center file overrides conflicting command-line origins.
    centerfile = path / "center.txt"
    np.savetxt(centerfile, TEST_ORIGIN.reshape(2, 3), fmt="%.17g")
    zero_options = tuple("0" if i % 2 else option for i, option in enumerate(ORIGIN_OPTIONS))
    log_hdf5 = run(*common, *zero_options, "--centerfile", str(centerfile),
                   "--evolved", "--hbods", "local-halo", "--dbods", "from-hdf5")
    log_ascii = run(*common, *ORIGIN_OPTIONS, "--evolved", "--hbods", "halo.txt",
                    "--dbods", "from-ascii")
    from_hdf5 = read_hdf5(path / "from-hdf5.h5", count, float_bytes=8, mass=0.05,
                          compression=expected_filter(log_hdf5))
    from_ascii = read_hdf5(path / "from-ascii.h5", count, float_bytes=8, mass=0.05,
                           compression=expected_filter(log_ascii))
    for values in (from_hdf5, from_ascii):
        check_center(values, "evolved disk")
        values[:, 1:] -= TEST_ORIGIN
    if planar:
        # The planar generator produced different particle draws across runs
        # with the same seed. Compare the sampled distributions.
        for values in (from_hdf5, from_ascii):
            np.testing.assert_array_equal(values[:, [3, 6]], 0)
        for columns in ((1, 2), (4, 5)):
            quantiles = [np.quantile(np.linalg.norm(values[:, columns], axis=1), [0.1, 0.5, 0.9])
                         for values in (from_hdf5, from_ascii)]
            np.testing.assert_allclose(*quantiles, rtol=0.03)
    else:
        np.testing.assert_allclose(from_hdf5, from_ascii, rtol=1e-10, atol=1e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_dir", type=Path, help="configured and built EXP directory")
    parser.add_argument("--bin-dir", type=Path, help="override build_dir/utils/ICs")
    parser.add_argument("--case", action="append", choices=CASES, help="run only this case; repeatable")
    parser.add_argument("--mpi-launcher", default="mpirun", help="MPI launcher with optional arguments")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=300, help="seconds allowed per generator run")
    parser.add_argument("--keep", action="store_true", help="keep scratch output after success")
    args = parser.parse_args()
    if args.ranks < 1 or args.timeout < 1:
        parser.error("--ranks and --timeout must be positive")
    bin_dir = (args.bin_dir or args.build_dir / "utils/ICs").resolve()
    model = Path(__file__).resolve().parent / "Halo/SLGridSph.model"
    launcher = shlex.split(args.mpi_launcher)
    if not launcher:
        parser.error("--mpi-launcher must contain a command")
    scratch = Path(tempfile.mkdtemp(prefix="exp-hdf5-ics-"))
    cases = {"slabics": paired_slab, "cubeics": cube, "gensph": sphere, "zangics": zang,
             "gendisk": disk, "gendisk2d": lambda *params: disk(*params, planar=True),
             "gendisk-gas": lambda *params: disk(*params, gas=True)}

    def run_case(name):
        path = scratch / name
        path.mkdir()
        executable = bin_dir / ("gendisk" if name == "gendisk-gas" else name)
        require(executable.is_file(), f"missing executable: {executable}")
        command = [str(executable)]
        if name in ("gensph", "gendisk", "gendisk2d", "gendisk-gas"):
            command = [*launcher, "-n", str(args.ranks), *command]
        invocation = 0

        def run(*options):
            nonlocal invocation
            invocation += 1
            log = path / f"run-{invocation}.log"
            with log.open("w") as output:
                print(shlex.join(command + list(options)), file=output, flush=True)
                subprocess.run([*command, *options], cwd=path, stdout=output,
                               stderr=subprocess.STDOUT, timeout=args.timeout, check=True,
                               env=dict(os.environ, OMP_NUM_THREADS="1"))
            return log

        cases[name](run, path, model)
        print(f"PASS {name}", flush=True)

    failed = False
    for name in dict.fromkeys(args.case or CASES):
        try:
            run_case(name)
        except (AssertionError, OSError, subprocess.SubprocessError, KeyError) as error:
            failed = True
            print(f"FAIL {name}: {error}", file=sys.stderr, flush=True)
    if failed:
        parser.exit(1, f"Test files and generator logs are in {scratch}\n")
    if args.keep:
        print(f"Test files and logs are in {scratch}")
    else:
        shutil.rmtree(scratch)


if __name__ == "__main__":
    main()
