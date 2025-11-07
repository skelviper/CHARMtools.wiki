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

## 11. Example: Visualization workflow (from `Cell3D_usage.ipynb`)

The notebook `Cell3D_usage.ipynb` in the repository demonstrates an end-to-end visualization flow that combines distance matrices, 3D scatter plots, and CIF export. The code below assumes you already created a `Cell3D` object named `cell` with accessibility counts in the `atac` column.

```python
import matplotlib.pyplot as plt

# 1. Distance matrix for chr1a:10–20 Mb (200 kb bins)
mat = cell.calc_distance_matrix(genome_coord="chr1a:10000000-20000000")
plt.imshow(mat, cmap="Reds_r")
plt.colorbar(label="3D distance (p.r.)")
plt.title("Contact matrix for chr1a:10Mb-20Mb")
plt.xlabel("Genomic Position (200 kb bins)")
plt.ylabel("Genomic Position (200 kb bins)")
plt.savefig("CHARMtools.wiki/figures/contact_matrix_chr1a_10Mb_20Mb.jpg", bbox_inches="tight")

# 2. Whole-cell 3D view
cell.plot3D(figsize=(5, 5), color_map="tab20", point_size=10)
plt.savefig("CHARMtools.wiki/figures/P9016.200k.Cell3D.jpg", bbox_inches="tight")

# 3. Chromosome-specific view colored by accessibility
cell.plot3D(
    genome_coord="chr1a",
    feature="atac",
    figsize=(5, 5),
    color_map="Reds",
    point_size=10,
)
plt.savefig(
    "CHARMtools.wiki/figures/P9016.200k.Cell3D.chr1a.atac.jpg",
    bbox_inches="tight",
)

# 4. Export to CIF for ChimeraX
cell.write_cif(output_path="P9016.200k.cif", factor_b="atac")
```

Resulting figures stored under `CHARMtools.wiki/figures/`:

![chr1a distance matrix](figures/contact_matrix_chr1a_10Mb_20Mb.jpg)
![Whole-cell 3D view](figures/P9016.200k.Cell3D.jpg)
![chr1a colored by accessibility](figures/P9016.200k.Cell3D.chr1a.atac.jpg)

For ChimeraX visualization, the notebook suggests running (after loading `P9016.200k.cif`): `show cartoons`, `set bgColor white`, `color bychain`, `lighting soft`.

## 12. Example: Spatial auto/cross-correlation

The same notebook includes a batched computation of spatial autocorrelation (`G(r)`) and cross-correlation (`C(r)`) across a panel of cells. The helper functions below rely on `CHARMtools.analysis.spatialstat` and assume:

- `cells` is a list of `Cell3D` objects populated with features `atac`, `atac_random`, `ct`, and `rna`.
- Each cell already contains accessibility counts so that queries like `df.query("atac > 0")` are valid.

```python
import numpy as np
import concurrent.futures
import multiprocessing
from functools import partial
from CHARMtools.analysis import spatialstat

def _calc_spatial_autocorr(cell, query, count_name=None):
    np.random.seed(42)
    df = cell.get_data().query(query).copy()
    if count_name is not None:
        df[count_name] = df[count_name].astype(int)
        points = np.repeat(df[["x", "y", "z"]].values, df[count_name].values, axis=0)
    else:
        points = df[["x", "y", "z"]].values.copy()

    if points.shape[0] > 5000:
        points = points[np.random.choice(points.shape[0], 5000, replace=False), :]
        return spatialstat.spatial_autocorr_3d(points, dr=0.5, max_dist=10, Nsim=4)[0]
    return np.array([np.nan] * 20)

def _calc_spatial_crosscorr(cell, query1, query2):
    np.random.seed(42)
    df = cell.get_data()
    points1 = df.query(query1)[["x", "y", "z"]].values.copy()
    points2 = df.query(query2)[["x", "y", "z"]].values.copy()
    if points1.shape[0] > 5000:
        points1 = points1[np.random.choice(points1.shape[0], 5000, replace=False), :]
    if points2.shape[0] > 5000:
        points2 = points2[np.random.choice(points2.shape[0], 5000, replace=False), :]
    return spatialstat.spatial_crosscorr_3d(points1, points2, dr=1, max_dist=10, Nsim=4)[0]

def _post_process_cor(autocorr):
    autocorr = np.array(autocorr, dtype=float)
    autocorr[np.isinf(autocorr)] = np.nan
    means = np.nanmean(autocorr, axis=0)
    stderr = np.nanstd(autocorr, axis=0) / np.sqrt(np.sum(~np.isnan(autocorr), axis=0))
    return means, stderr

with concurrent.futures.ProcessPoolExecutor(
    max_workers=50, mp_context=multiprocessing.get_context("fork")
) as executor:
    cor_atac = list(
        executor.map(
            partial(_calc_spatial_autocorr, query="atac > 0", count_name="atac"), cells
        )
    )
    cor_atac_random = list(
        executor.map(
            partial(_calc_spatial_autocorr, query="atac_random > 0", count_name=None),
            cells,
        )
    )

means_atac, stderr_atac = _post_process_cor(cor_atac)
means_atac_random, stderr_atac_random = _post_process_cor(cor_atac_random)

with concurrent.futures.ProcessPoolExecutor(
    max_workers=50, mp_context=multiprocessing.get_context("fork")
) as executor:
    atac_vs_rna = list(
        executor.map(
            partial(_calc_spatial_crosscorr, query1="atac > 0", query2="rna > 0"), cells
        )
    )
    me3_vs_rna = list(
        executor.map(
            partial(_calc_spatial_crosscorr, query1="ct > 0", query2="rna > 0"), cells
        )
    )

means_atac_rna, stderr_atac_rna = _post_process_cor(atac_vs_rna)
means_me3_rna, stderr_me3_rna = _post_process_cor(me3_vs_rna)
```

Plotting the summarized statistics yields the figures saved in `figures/`:

```python
import matplotlib.pyplot as plt

r_auto = np.arange(0.25, 10, 0.5)
plt.figure(figsize=(4, 4))
start_i = 2
plt.errorbar(
    r_auto[start_i:],
    means_atac[start_i:],
    yerr=stderr_atac[start_i:],
    label="Accessibility",
    fmt="-o",
    color="#0570b0",
)
plt.errorbar(
    r_auto[start_i:],
    means_atac_random[start_i:],
    yerr=stderr_atac_random[start_i:],
    label="Acc shuffle",
    fmt="-o",
    color="#a6bddb",
)
plt.axhline(y=1, color="black", linestyle="--")
plt.xlabel("Distance (p.r.)")
plt.ylabel("G(r)")
plt.legend()
plt.savefig("CHARMtools.wiki/figures/spatial_autocorr_atac_mesc.pdf", bbox_inches="tight")

r_cross = np.arange(0.5, 10, 1)
plt.figure(figsize=(4, 4))
start_i = 1
plt.errorbar(
    r_cross[start_i:],
    means_atac_rna[start_i:],
    yerr=stderr_atac_rna[start_i:],
    label="ATAC vs RNA",
    fmt="-o",
    color="#ff7f0e",
)
plt.errorbar(
    r_cross[start_i:],
    means_me3_rna[start_i:],
    yerr=stderr_me3_rna[start_i:],
    label="CT vs RNA",
    fmt="-o",
    color="#1f77b4",
)
plt.axhline(y=1, color="black", linestyle="--")
plt.xlabel("Distance (p.r.)")
plt.ylabel("C(r)")
plt.legend()
plt.savefig(
    "CHARMtools.wiki/figures/spatial_crosscorr_atac_rna_me3_rna_mesc.pdf",
    bbox_inches="tight",
)
```

![Spatial autocorrelation](figures/spatial_autocorr_atac_mesc.pdf)
![Spatial cross-correlation](figures/spatial_crosscorr_atac_rna_me3_rna_mesc.pdf)

---

Use this page as a map while reading the source files—each method name above corresponds to a function that actually exists in the repository today, so you do not spend time chasing non-existent APIs.
