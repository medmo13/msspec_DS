# MsSpec — Build & Run (msspec_standard)

Source: MsSpec `msspec_python3` source archive
Target: `msspec_standard/`
Venv: `msspec_standard/_venv`
Verified: 2026-09-29, Python 3.14.4, gfortran 15.2.0, numpy 2.5.3, scipy 1.18.1.

## 1. Unpack

```bash
mkdir -p msspec_standard
unzip -q -o msspec_python3-master.zip -d msspec_standard
# -> msspec_standard/msspec_python3/{src,doc,tests,utils,Makefile,README.md}
```

## 2. Venv + Python deps (nogui, no wxPython)

```bash
python3 -m venv msspec_standard/_venv
source msspec_standard/_venv/bin/activate
pip install --upgrade pip setuptools wheel
pip install numpy scipy
pip install ase h5py ipython lxml matplotlib Pint pandas terminaltables setuptools-scm pycairo
```

Installed: `ase 3.29.0, numpy 2.5.3, scipy 1.18.1, h5py 3.16.0, matplotlib 3.11.2,
pandas 3.0.6, Pint 0.26.1, pycairo 1.29.1, terminaltables 3.1.10`.

System needs: `gfortran`, `liblapack.so.3`, `libcairo2-dev` (already present).

## 3. Build Fortran bindings

Upstream `make pybinding` fails on modern toolchain for two reasons, fixed below.

```bash
SRC=msspec_standard/msspec_python3/src
source msspec_standard/_venv/bin/activate

# phagen -> libphagen.so
cd $SRC/msspec/phagen/fortran
make all BUILDDIR=$SRC/msspec/phagen/fortran/build VERBOSE=1

# spec -> _phd_se/mi/ce, _eig_mi/pw, _comp_curves (.so)
cd $SRC/msspec/spec/fortran
make all BUILDDIR=$SRC/msspec/spec/fortran/build VERBOSE=1
ls -lh $SRC/msspec/phagen/fortran/*.so $SRC/msspec/spec/fortran/*.so
```

Expected: `libphagen.so` (634K), `_phd_se` (605K), `_phd_mi` (517K),
`_phd_ce` (533K), `_eig_mi` (489K), `_eig_pw` (677K), `_comp_curves` (316K).

Or repeat with: `./rebuild.sh` (does both + reinstall).

## 4. Fixes applied

1. Absolute `BUILDDIR` — numpy>=2 f2py uses meson backend; relative `-I./build`
   fails with `Include dir ./build does not exist`. Passing absolute path fixes it.
2. `src/msspec/spec/fortran/eig/common/plotfd.f:10` — added missing `USE DIM_MOD`
   (all `phd_*/plotfd.f` have it). Without it: `Error: Variable 'natm' cannot appear...`.
3. `src/msspec/VERSION` — zip has no `.git`, `git describe` is empty. Wrote `4.2.0`
   (PEP440) so `pip install -e src/` works.
4. `src/msspec/calcio.py:673` — `np.chararray((nlines,4),unicode=True)` removed in
   numpy 2. Replaced with `np.full((nlines,4), str(...), dtype='U64')`.
   Without it `run_spec()` fails with `module 'numpy' has no attribute 'chararray'`.

## 5. Install package

```bash
source msspec_standard/_venv/bin/activate
pip install -e msspec_standard/msspec_python3/src/
python -c "from msspec.calculator import MSSPEC; print('ok')"
```

## 6. Run smoke test

```bash
source msspec_standard/_venv/bin/activate
cd msspec_standard
python run_example.py
```

`run_example.py` builds 12-atom Cu cluster, `MSSPEC(spectroscopy='PED')`,
`get_theta_scan(level='2p3/2', theta=[-10,0,10], kinetic_energy=500.0)`.

Expected tail:

```
########## END OF THE POLAR PHOTOELECTRON DIFFRACTION CALCULATION ##########
atoms=12 absorber=7
dsets=1 rows=3 xsec=[0.0328131, 0.138356, 0.0378795]
OK
```

Outputs go to `./calc_example/{input,output}/` (`input.ms`, `spec.dat`,
`cluster.clu`, `tmatrix.tl`, `results.dat`). Delete with `calc.shutdown()`.

## 7. Files and further docs

- `BUILD.md` — this file
- `../USAGE.md` — how to run everything (commands for venv, Materials, benchmarks)
- `../Materials/RERUN_COMPARE_20260929.md` — rerun-vs-baseline record
- `../test_materials/BENCHMARK.md`, `../test_materials_lowKE/BENCHMARK.md` — benchmark tables
- `rebuild.sh` — rebuild Fortran + reinstall
- `run_example.py` — minimal PED test
- `msspec_python3/` — unpacked source (patched: `eig/common/plotfd.f`, `calcio.py`; created: `msspec/VERSION`)
- `_venv/` — working venv
