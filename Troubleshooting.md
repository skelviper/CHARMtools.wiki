# Troubleshooting Guide

This page focuses on issues that arise with the code currently present in the `CHARMtools` folder. Always check that you have followed the [Installation Guide](Installation-Guide) before diving into specific errors.

## 1. Installation & environment

### `ModuleNotFoundError: utils` or `obj`
- **Cause**: `PYTHONPATH` does not include both `/path/to/CHARMtools` *and* `/path/to/CHARMtools/CHARMtools`.
- **Fix**:
  ```bash
  export CHARMTOOLS_ROOT=/path/to/CHARMtools
  export PYTHONPATH="${CHARMTOOLS_ROOT}:${CHARMTOOLS_ROOT}/CHARMtools:${PYTHONPATH}"
  ```
  Re-run the command in the same shell.

### `attempted relative import beyond top-level package`
- **Cause**: Running a script (e.g., `cli.py`) from outside the `CHARMtools` directory.
- **Fix**: `cd /path/to/CHARMtools/CHARMtools` before invoking `python CHARMtools.py …` or `python -m CHARMtools.cli …`.

### Missing compiled dependencies
- **Symptoms**: Errors such as `ModuleNotFoundError: cooltools`, `ImportError: pybedtools`.
- **Fix**: Create the `conda`/`mamba` environment listed in the installation guide. These packages are required by `utils/` and `obj/` modules during import.

## 2. CLI issues

### `python CHARMtools.py clean_leg` hangs without output
- **Cause**: Input `.pairs` file is extremely large; `parse_pairs` reads it entirely before printing anything.
- **Fix**: Monitor progress via `pv`/`gzip -l` or split the file prior to running `clean_leg`. The script logs progress to `stderr` once the first chunk is processed.

### `clean3` removes everything
- **Cause**: The `-q/--quantile` argument is parsed as `int`, so values `<1` become `0`.
- **Fix**: Pass `-q 0` to keep all beads or edit `cli.py` to change `type=int` to `float` before rerunning.

### `tdg2pairs`/`tdg2cif` complain about `Cell3D` imports
- **Cause**: `PYTHONPATH` is missing; see Section 1.
- **Fix**: Export the two paths and rerun `python -m CHARMtools.cli …`.

## 3. Data loading problems

### `ValueError` while reading `.3dg`
- **Fix**:
  ```python
  from CHARMtools.utils.CHARMio import parse_3dg
  tdg = parse_3dg("file.3dg", sorting=True)
  tdg.head()
  ```
  Inspect the first few lines with `head file.3dg` and ensure the file contains `chr pos x y z`.

### `.pairs` parsing errors
- **Fix**:
  ```python
  from CHARMtools.utils.CHARMio import parse_pairs
  pairs = parse_pairs("sample.pairs.gz")
  print(pairs.attrs.get("comments", [])[:2])
  ```
  If the file is uncompressed, rename it without `.gz`. `parse_pairs` expects tab-delimited data with comment headers.

## 4. Memory & performance

### Running out of RAM when constructing `Cell3D`
- **Fix**: Set `on_disk=True` during construction and use `cell.to_memory()` only for the operations that require full access.
  ```python
  cell = Cell3D(cellname="large", resolution=10_000, tdg_path="large.3dg", on_disk=True)
  ```

### Slow nearest-neighbor computations
- **Fix**: Build the KD-tree once and reuse it via methods such as `add_feature_in_radius` or `calc_intermingling`. Also ensure `scipy` and `scikit-learn` are compiled with optimized BLAS libraries.

## 5. Analysis API pitfalls

### Treating properties as functions
- **Symptom**: `TypeError: 'dict' object is not callable` when running `cell.coordinate_ranges()`.
- **Fix**: Access properties without parentheses:
  ```python
  ranges = cell.coordinate_ranges
  com = cell.center_of_mass
  chroms = cell.chromosomes
  ```

### `AttributeError: 'Cell3D' object has no attribute 'plot_3d_structure'`
- **Cause**: The implemented function is `plot3D`, not `plot_3d_structure`.
- **Fix**: Call `cell.plot3D(...)` and other names exactly as defined in `cell3d_visualization.py`.

### `subset` signature confusion
- **Fix**: Use the `genome_coord` string notation instead of keyword arguments:
  ```python
  chr1_subset = cell.subset("chr1a:0-5_000_000")
  cell.subset("chr1b:0-1_000_000", in_place=True)
  ```

### `ModuleNotFoundError: cooltools` when calling `pairs_manipulations`
- **Fix**: Install `cooltools` (`mamba install -c conda-forge cooltools`) or remove imports that rely on it if you do not use those utilities.

## 6. Visualization hiccups

- **`ImportError: matplotlib`** – Install `matplotlib` and `seaborn`. All plotters in `cell3d_visualization.py` rely on them.
- **Blank plots** – Check that the requested feature or chromosome exists (`feature_name in cell.tdg.columns`). The plotting functions raise `ValueError` if no data is found.

## 7. Getting more help

1. Reproduce the problem with `PYTHONPATH` prints enabled:
   ```bash
   echo $PYTHONPATH
   ```
2. Re-run the failing command with `PYTHONPATH` exported explicitly in front of it.
3. If the issue persists, capture the full stack trace plus the command you executed and file it in the repository’s issue tracker.
