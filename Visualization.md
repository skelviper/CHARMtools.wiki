# Visualization

The visualization layer in this repository is implemented in two modules:

- `obj/cell3d_visualization.py` – plotting utilities attached to every `Cell3D` instance
- `obj/multicell3d_visualization.py` – higher-level plots for `MultiCell3D`

This page documents the functions that actually exist in those files.

## 1. 3D structure plots (`Cell3DVisualization.plot3D`)

General usage:

```python
fig, ax = cell.plot3D(
    feature="H3K4me3",
    genome_coord=None,
    smooth=False,
    color_map="viridis",
    point_size=20,
    alpha=0.7,
    title="3D structure",
)
```

- Returns `(fig, ax)`; the figure is generated via `matplotlib`.
- Set `feature=None` to color each bead by chromosome.
- Provide `genome_coord` to focus on one chromosome/region.

### Example: whole-cell view

```python
cell.plot3D(figsize=(5, 5), color_map="tab20", point_size=10)
plt.savefig("CHARMtools.wiki/figures/P9016.200k.Cell3D.jpg", bbox_inches="tight")
```

![Whole-cell 3D view](figures/P9016.200k.Cell3D.jpg)

### Example: chromosome 1a colored by accessibility

```python
cell.plot3D(
    genome_coord="chr1a",
    feature="atac",
    figsize=(5, 5),
    color_map="Reds",
    point_size=10,
)
plt.savefig("CHARMtools.wiki/figures/P9016.200k.Cell3D.chr1a.atac.jpg", bbox_inches="tight")
```

![Chromosome 1a colored by accessibility](figures/P9016.200k.Cell3D.chr1a.atac.jpg)

## 2. Distance matrices (`plot_distance_matrix`)

```python
fig, ax = cell.plot_distance_matrix(
    genome_coord="chr1a:0-800000",
    method="euclidean",
    figsize=(6, 5),
    color_map="magma",
    title="chr1a distance matrix"
)
```

- Accepts any metric supported by `scipy.spatial.distance.pdist`.
- Works on the in-memory TDG table; call `cell.to_memory()` first if the data lives on disk.

### Example: chr1a 10–20 Mb (200 kb bins)

```python
mat = cell.calc_distance_matrix(genome_coord="chr1a:10000000-20000000")
plt.imshow(mat, cmap="Reds_r")
plt.colorbar(label="3D distance (p.r.)")
plt.title("Contact matrix for chr1a:10Mb-20Mb")
plt.xlabel("Genomic Position (200 kb bins)")
plt.ylabel("Genomic Position (200 kb bins)")
plt.savefig("CHARMtools.wiki/figures/contact_matrix_chr1a_10Mb_20Mb.jpg", bbox_inches="tight")
```

![Distance matrix example (chr1a:10–20 Mb, 200 kb bins)](figures/contact_matrix_chr1a_10Mb_20Mb.jpg)

## 3. Feature distributions (`plot_feature_distribution`)

```python
fig, ax = cell.plot_feature_distribution(
    feature_name="H3K27ac",
    bins=40,
    color="steelblue",
    title="H3K27ac histogram"
)
```

Displays a histogram for a numeric column already present in `cell.tdg`.

## 4. Radial distributions (`plot_radial_distribution`)

```python
fig, ax = cell.plot_radial_distribution(
    feature_name="H3K4me3",
    n_bins=20,
    figsize=(6, 4),
    color_map="plasma"
)
```

- Internally calls `calc_radial_position` if the radial column is missing.
- The plot summarizes average feature values across radial bins.

## 5. Chromosome comparisons (`plot_chromosome_comparison`)

```python
fig, ax = cell.plot_chromosome_comparison(
    feature_name="H3K4me3",
    figsize=(10, 4)
)
```

Creates side-by-side box plots comparing a feature between chromosomes present in the TDG table.

## 6. Multi-cell visualizations

`obj/multicell3d_visualization.py` currently provides two main entry points:

### 6.1 `MultiCell3DVisualization.plot_diff(diff, chrom_plot)`

```python
diff = multi.FindMarkers(
    matrix_key="radial",
    cellnames_group1=["cell_a", "cell_b"],
    cellnames_group2=["cell_c"]
)
multi.plot_diff(diff, chrom_plot="chr1")
```

Assumes `diff` is a DataFrame with `chrom`, `pos`, `mean_group1`, `mean_group2`, and `p_value_adj` columns; significant loci are highlighted automatically.

### 6.2 `MultiCell3DVisualization.plot_radial_position(...)`

```python
multi.add_matrix_to_anndata("radial", matrix_data=pd.DataFrame(radial.reshape(1, -1)))
multi.plot_radial_position(
    adata_name="radial",
    group_by="cell_type",
    genome_coord="chr1:0-5_000_000",
    groups=["day0", "day3"],
    merge_alleles=True,
    figsize=(8, 4)
)
```

- Pulls an AnnData matrix that was previously registered through `add_matrix_to_anndata`.
- Supports faceting by chromosome, filtering groups, and toggling whether alleles should be merged.

## 7. Saving figures

Every plotting function in `cell3d_visualization.py` accepts a `save_path` or returns a `matplotlib` figure. Use standard Matplotlib APIs to customize or export:

```python
fig, ax = cell.plot3D(feature="H3K4me3")
ax.set_title("Allele-specific structure")
fig.savefig("structure.png", dpi=300, bbox_inches="tight")
```

## 8. CIF export and ChimeraX rendering

`Cell3DIO.write_cif` converts a bead table into a CIF file for molecular viewers:

```python
cell.write_cif(output_path="P9016.200k.cif", factor_b="atac")
```

After loading the CIF into ChimeraX, a simple styling recipe:

```
show cartoons
set bgColor white
color bychain
lighting soft
```

![ChimeraX rendering](figures/chimerax_vis.jpg)

## 9. Dependencies

- `matplotlib` (required)
- `seaborn` (used by `plot_distance_matrix`)
- `numpy`, `scipy` for calculations and interpolation

Make sure these libraries are installed in the environment you created during installation.
