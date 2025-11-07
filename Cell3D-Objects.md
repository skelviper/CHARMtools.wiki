# Cell3D Objects

`Cell3D` and `MultiCell3D` live under `CHARMtools/obj/` and combine multiple mixin classes (`cell3d_core`, `cell3d_data`, `cell3d_features`, `cell3d_spatial`, `cell3d_io`, `cell3d_visualization`, `cell3d_analysis`, `cell3d_utils`, `cell3d_dev`). This page lists the parts of the API that are implemented in the repository so you can align your scripts with the code that actually exists.

> ℹ️ All examples assume `PYTHONPATH` includes both `/path/to/CHARMtools` and `/path/to/CHARMtools/CHARMtools` as described in the [Installation Guide](Installation-Guide).

## 1. Constructing `Cell3D`

```python
from CHARMtools.obj import Cell3D
from CHARMtools.utils.CHARMio import parse_3dg

tdg = parse_3dg("cells/GM12878.3dg", sorting=True)
cell = Cell3D(
    cellname="GM12878",
    resolution=10_000,
    tdg_path=tdg.reset_index(),   # pandas DataFrame with chrom/pos/x/y/z
    on_disk=False,
)
```

- `tdg_path` accepts either a pandas DataFrame or the path to a `.3dg`/`.xyz` file.
- `on_disk=True` stores the TDG table in an HDF5 file via `Cell3DCore.to_disk`, freeing RAM until you call `to_memory()`.
- The `type="pairs"` code path in `Cell3DCore.__init__` delegates to `_fdg_from_pairs`, which is intentionally unimplemented; use `charm_preprocess/tdg2pairs.py` to convert structures instead.

## 2. Inspecting data

```python
cell.get_info()
print("Chromosomes:", cell.chromosomes)
print("Range:", cell.coordinate_ranges)
print("Center of mass:", cell.center_of_mass)
print("Features on object:", cell.features)
```

The fields above are properties, so call them without parentheses.

## 3. Access helpers (`cell3d_data.py`)

| Method | Description |
|--------|-------------|
| `get_data(genome_coord=None, if_dense=False, if_sort=True)` | Returns a copy of the TDG table (optionally limited to `chr:start-end`). Use `if_dense=True` to materialize empty bins after calling `add_chrom_length`. |
| `get_data_slice`, `get_data_cluster`, `get_data_sphere` | Convenience filters for genomic intervals, cluster labels, or Euclidean spheres. |
| `get_feature_vec(feature_name)` | Returns a NumPy vector for a column that was previously appended. |
| `add_knn_density(k=10, column_name="knn_density")` | Adds local density based on the k nearest neighbors. |
| `add_feature_in_radius(feature, radius, aggregation="sum", …)` | Aggregates feature values for every bead using a KD-tree. |
| `calc_distance_matrix`, `calc_feature_matrix`, `calc_feature_proximity_matrix` | Generate numeric matrices that can be exported or plotted. |

## 4. Feature loaders (`cell3d_features.py`)

- `add_bed_data(path, column_name, type="allelic_resolved", peaks=None, flank=0, keep_3prime=True)`  
  Parses BED/fragment files with `pybedtools`, collapses intervals, and stores hit counts at bead positions. Returns nothing but mutates `cell.tdg`.

- `add_bedGraph_data(path, column_name, type="allelic_resolved")`  
  Intersects the bead grid with bedGraph segments and appends the aggregated value.

- `add_RNA_data(rnag1, rnag2, genes, cellname=None, column_name=None, type="tss"|"gene")`  
  Merges RNA counts from genome1/genome2 matrices and deposits values at gene TSS positions.

- `add_chrom_length(chrom_length_path)` and `calc_expected(n_diag=None)` populate metadata used by dense conversions or expected contact estimates.

Every successful call pushes the column name into `cell.features` and may add QC metrics to `cell.metadata`.

## 5. Spatial metrics (`cell3d_spatial.py`)

| Function | Purpose |
|----------|---------|
| `calc_intermingling(chrom1, chrom2, radius)` | Quantifies bead mixing between two chromosomes. |
| `calc_3D_cluster(method='dbscan'|'kmeans', …)` | Assigns spatial clusters to beads. |
| `point_to_3Dcluster(point_coords, cluster_column)` | Finds the cluster closest to a given point. |
| `calc_scABC_pred_gene`, `expandStructure` | Specialized utilities for accessibility scoring and radial expansion. |
| `calc_radial_position(center=None, returnValue=False, if_rank=False)` | Computes radial distances and optionally stores them. |
| `feature_radial_distribution(feature_name, n_bins)` | Bins radial positions conditioned on a feature. |
| `calc_radius_gyration(by_chromosome=False)` | Returns either a global Rg scalar or a dict keyed by chromosome. |
| `calc_feature_distances(feature_name, reference_points=None)` | Distances from feature-positive beads to the provided reference set. |
| `calc_singlecell_compartment(feature_name, method='kmeans'|'threshold')` | Writes compartment labels based on a feature column. |
| `calc_volume(method='convex_hull')`, `calc_structural_metrics()`, `calc_chromosome_territories_metrics()` | Aggregate structure summaries for QC. |

## 6. Visualization (`cell3d_visualization.py`)

```python
cell.plot3D(feature="H3K4me3", point_size=20, alpha=0.6)
cell.plot_distance_matrix(genome_coord="chr1a:0-500000")
cell.plot_feature_distribution("H3K27ac", bins=30)
cell.plot_radial_distribution("H3K4me3", n_bins=15)
cell.plot_chromosome_comparison("H3K27ac")
```

All functions rely on `matplotlib` (and `seaborn` for distance matrices). Each call returns `(fig, ax)` so you can add titles or save the figure manually.

## 7. I/O helpers (`cell3d_io.py`)

- `write_cif`, `write_pdb`, `write_xyz`: export 3D coordinates to common structure formats.  
- `write_tdg2pairs(output_path, distance=2)`: derives contact pairs by building a KD-tree in 3D space.  
- `write_csv`, `export_summary`: persist bead tables or metadata snapshots for downstream notebooks.

All routines expect that `cell.tdg` is in memory; call `cell.to_memory()` if you previously offloaded to disk.

## 8. Structure comparison (`cell3d_analysis.py`)

`calculate_RMSD`, `compare_structures`, `calc_pairs_3d_dist`, and helper functions `_procrustes_align` and `_roated_hic_mat` live in `cell3d_analysis.py`. They accept two `Cell3D` objects and return RMSD/correlation scores or report 3D distances for a `.pairs` table.

## 9. MultiCell3D

```python
from CHARMtools.obj import MultiCell3D

multi = MultiCell3D([cell_a, cell_b, cell_c])
print(multi.get_info())
subset = multi.subset(["cell_a", "cell_b"])
matrix = multi.get_data(nproc=8)
multi.plot_radial_position("radial", group_by="cell_type")
```

Key capabilities reside in:

- `multicell3d_core.py`: metadata builders, AnnData integration (`add_matrix_to_anndata`, `get_anndata`, `remove_anndata_matrix`)
- `multicell3d_analysis.py`: differential comparisons via `FindMarkers`, `zoomify_matrix`
- `multicell3d_visualization.py`: radial plots and differential traces
- `multicell3d_io.py`: loaders such as `load_CHARM` and `load_cells`

## 10. Dev helpers

`cell3d_dev.py` contains force-directed graph (FDG) prototyping code (`_fdg`, `_calc_forces`, `optimize_structure`) that is still experimental. Unless you are extending the repository, you can ignore these functions.

## 11. Related examples

- Visualization-oriented tutorials (distance matrices, 3D views, CIF export, ChimeraX rendering) are documented in [Visualization](Visualization#1-3d-structure-plots-cell3dvisualizationplot3d) with complete code blocks and figures.
- Spatial autocorrelation and cross-correlation workflows, including multiprocessing helpers and result plots, are covered in [Analysis Tools](Analysis-Tools#4-spatial-statistics-spatialstatpy).

---

Use this page as a map while reading the source files—each method name above corresponds to a function that actually exists in the repository today, so you do not spend time chasing non-existent APIs.
