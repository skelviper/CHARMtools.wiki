# Installation Guide

This guide reflects the current repository layout under `CHARMtools/`. The project does **not** ship a Python package or wheel, so you will work directly from the source tree.

## 1. Requirements

- **Python**: 3.9–3.11 (the code imports `typing` features from 3.9+ and has no 3.12 fixes yet)
- **Compiler toolchain**: `gcc`, `gfortran`, and development headers for zlib; required by `pybedtools`, `cooltools`, and `numba`
- **System packages**: `bedtools`, `git`, `make` (install via your package manager)
- **Optional**: R 4.x if you plan to reuse the legacy R scripts under `analysis/`

## 2. Create an environment

The quickest way is to create a fresh conda/mamba environment so that the compiled dependencies (`pybedtools`, `numba`, `cooltools`) link against a consistent toolchain.

```bash
mamba create -n charmtools -c conda-forge -c bioconda \
    python=3.10 numpy pandas scipy scikit-learn matplotlib seaborn \
    pybedtools numba cooler cooltools tqdm joblib anndata
mamba activate charmtools
```

If you prefer `pip`, install the same packages manually after creating a `venv` and make sure the compiler toolchain is available on PATH.

## 3. Clone the repository

```bash
git clone https://github.com/skelviper/CHARMtools.git
cd CHARMtools
```

The repository does **not** contain `setup.py`, `pyproject.toml`, or `requirements.txt`, so `pip install -e .` will fail. All code is imported directly from this folder.

## 4. Configure `PYTHONPATH`

Modules inside the tree mix package-style imports (`from CHARMtools.obj import …`) with top-level imports (`from utils import …`). The safest way to satisfy both is to add **two** paths to `PYTHONPATH`:

```bash
export CHARMTOOLS_ROOT=/path/to/CHARMtools
export PYTHONPATH="${CHARMTOOLS_ROOT}:${CHARMTOOLS_ROOT}/CHARMtools:${PYTHONPATH}"
```

- `${CHARMTOOLS_ROOT}` exposes the package `CHARMtools` (so `from CHARMtools.obj import Cell3D` works).
- `${CHARMTOOLS_ROOT}/CHARMtools` exposes sibling modules such as `utils` for scripts that still import them as top-level packages.

Add the two exports to your shell profile if you use CHARMtools regularly.

## 5. Verify the CLI entry point

Only `CHARMtools.py` wires the preprocessing sub-commands without importing the visualization stack, so start there:

```bash
cd "$CHARMTOOLS_ROOT/CHARMtools"
python CHARMtools.py --help
python CHARMtools.py clean_leg -h
```

The newer `cli.py` exposes `tdg2cif`/`tdg2pairs`, but it imports the `obj` package during argument parsing. Ensure the environment variables from step 4 are set before running:

```bash
PYTHONPATH="${CHARMTOOLS_ROOT}:${CHARMTOOLS_ROOT}/CHARMtools:$PYTHONPATH" \
python -m CHARMtools.cli tdg2cif -h
```

## 6. Verify the Python API

Once dependencies are installed and `PYTHONPATH` is in place, the Cell3D classes import correctly:

```bash
PYTHONPATH="${CHARMTOOLS_ROOT}:${CHARMTOOLS_ROOT}/CHARMtools:$PYTHONPATH" python - <<'PY'
from CHARMtools.obj import Cell3D
from CHARMtools.utils.CHARMio import parse_3dg

print("Cell3D version:", Cell3D.__mro__[0].__module__)
tdg = parse_3dg("tests/example.3dg")  # replace with your file
cell = Cell3D(cellname="demo", resolution=40000, tdg_path=tdg)
print(cell.summary())
PY
```

If you see `ModuleNotFoundError: utils`, double-check that the second path (`.../CHARMtools`) is still appended to `PYTHONPATH`.

## 7. Updating and removing

- **Update code**:
  ```bash
  cd "$CHARMTOOLS_ROOT"
  git pull origin main
  ```
- **Update dependencies**: rerun the `mamba install …` command with `--update-all`, or `pip install --upgrade <package>`.
- **Remove**:
  ```bash
  mamba env remove -n charmtools   # or deactivate/delete your venv
  rm -rf "$CHARMTOOLS_ROOT"
  ```

## 8. Troubleshooting

- `ImportError: attempted relative import beyond top-level package` – usually indicates that `PYTHONPATH` only contains the outer directory. Re-export both entries as shown above.
- `ModuleNotFoundError: cooltools` (or other scientific libs) – ensure the dependency list in step 2 is fully installed. Some modules (e.g., `utils/pairs_manipulations.py`) import `cooltools` during module import, so missing packages surface early.
- `pybedtools` build issues – install `bedtools` via your package manager and export `BT_BEDTOOLS_PATH` if it lives outside of PATH.

With these steps you can run the preprocessing scripts and import the Cell3D/MultiCell3D classes that live inside the `obj/` folder.
