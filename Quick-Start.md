# Quick Start Guide

This walkthrough uses the code that ships in `CHARMtools/obj` and `CHARMtools/utils`. Make sure you have followed the steps in the [Installation Guide](Installation-Guide) so that both `CHARMtools` and `utils` resolve on `PYTHONPATH`.

## 0. Prerequisites

```bash
export CHARMTOOLS_ROOT=/path/to/CHARMtools
export PYTHONPATH="${CHARMTOOLS_ROOT}:${CHARMTOOLS_ROOT}/CHARMtools:${PYTHONPATH}"
python - <<'PY'
from CHARMtools.obj import Cell3D
print("Cell3D ready")
PY
```

If the last command prints `Cell3D ready`, you can continue.

## 1. Create a `Cell3D` object

### From a DataFrame

```python
import numpy as np
import pandas as pd
from CHARMtools.obj import Cell3D

records = []
for chrom in ("chr1a", "chr1b"):
    for pos in range(0, 4_000_000, 40_000):
        records.append([chrom, pos, *np.random.randn(3)])

tdg_df = pd.DataFrame(records, columns=["chrom", "pos", "x", "y", "z"])
cell = Cell3D(cellname="demo", resolution=40_000, tdg_path=tdg_df)
cell.get_info()
```

### From a `.3dg` file

```python
from CHARMtools.utils.CHARMio import parse_3dg

tdg = parse_3dg("path/to/cell.3dg", sorting=True)
cell = Cell3D(cellname="cell01", resolution=10_000, tdg_path=tdg.reset_index())
```

## 2. Inspect basic properties

```python
print("Chromosomes:", cell.chromosomes)
print("Coordinate ranges:", cell.coordinate_ranges)
print("Center of mass:", cell.center_of_mass)
print("Total bins:", len(cell))
summary = cell.summary()
```

`chromosomes`, `coordinate_ranges`, and `center_of_mass` are properties, so call them without parentheses.

## 3. Access and subset data

```python
all_data = cell.get_data()
chr1_window = cell.get_data("chr1a:2_000_000-3_500_000")
dense_chr1 = cell.get_data("chr1a:0-4_000_000", if_dense=True)

chr1_subset = cell.subset("chr1a:1_000_000-2_000_000")
cell.subset("chr1b:0-1_000_000", in_place=True)
```

## 4. Add features

These helpers live in `cell3d_features.py` and rely on `pybedtools`.

```python
cell.add_bed_data(
    path="fragments/H3K4me3.bed.gz",
    column_name="H3K4me3",
    type="allelic_resolved",
    keep_3prime=True,
)

cell.add_bedGraph_data(
    path="signals/H3K27ac.bedgraph",
    column_name="H3K27ac",
    type="diploid"  # or "allelic_resolved"
)

cell.add_RNA_data(
    rnag1=pd.read_csv("rna/counts.g1.tsv", sep="\t"),
    rnag2=pd.read_csv("rna/counts.g2.tsv", sep="\t"),
    genes=pd.read_csv("rna/genes.bed", sep="\t", header=None),
    column_name="RNA_UMI",
    type="tss"
)
```

`cell.features` lists every appended column, and `cell.metadata` stores FRIP and other stats.

## 5. Spatial and structural analyses

```python
dist_mat = cell.calc_distance_matrix("chr1a:0-2_000_000")
intermingling = cell.calc_intermingling("chr1a", "chr1b", radius=1.5)
radial = cell.calc_radial_position(if_rank=True, returnValue=True)
rg_all = cell.calc_radius_gyration()
rg_by_chr = cell.calc_radius_gyration(by_chromosome=True)
volume = cell.calc_volume(method="convex_hull")
```

Expect numpy arrays as return values. Long-running computations require all required libraries (`scipy`, `sklearn`) to be installed.

## 6. Visualization

All available plotters live in `cell3d_visualization.py`.

```python
cell.plot3D(feature="H3K27ac", point_size=15, alpha=0.6)
cell.plot_distance_matrix(genome_coord="chr1a:0-1_000_000", color_map="magma")
cell.plot_feature_distribution("H3K4me3", bins=40)
cell.plot_radial_distribution("H3K4me3", n_bins=15)
```

Each plotting function returns `(fig, ax)` so you can further customize or save the figure.

## 7. Export results

```python
cell.write_cif(output_path="cell01.cif")
cell.write_pdb(output_path="cell01.pdb")
cell.write_xyz(output_path="cell01.xyz")
cell.write_csv(output_path="cell01_coords.csv", include_features=True)
cell.write_tdg2pairs(output_path="cell01.derived.pairs", distance=3)
```

## 8. Work with multiple cells

```python
from CHARMtools.obj import MultiCell3D

cells = [Cell3D(cellname=f"cell{i}", resolution=10_000, tdg_path=tdg_df) for i in range(3)]
multi = MultiCell3D(cells)
print(multi.get_info())
subset = multi.subset(["cell0", "cell2"])

# Example: compare radial positions stored in AnnData
multi.add_matrix_to_anndata("radial", pd.DataFrame(radial.reshape(1, -1)))
multi.plot_radial_position("radial", group_by="cellname")
```

Refer to `obj/multicell3d_core.py` and `obj/multicell3d_visualization.py` for the full method list.

## 9. Common pitfalls

- **Properties vs. methods** – `chromosomes`, `coordinate_ranges`, and `center_of_mass` are properties; drop the parentheses when reading them.
- **Imports fail** – re-run the `PYTHONPATH` exports from step 0 whenever you start a new shell.
- **Missing dependencies** – `pybedtools`, `cooltools`, `numba`, `anndata`, and `sklearn` are required by different modules; install all of them up front.
- **Large data** – set `on_disk=True` during `Cell3D` construction and call `cell.to_memory()` only for specific analyses.

Once you are comfortable with these building blocks, dive into the [Cell3D Objects](Cell3D-Objects) page for a deeper tour and visit [Data Preprocessing](Data-Preprocessing) to prepare your `.pairs`/`.3dg` inputs.
