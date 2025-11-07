# Data Preprocessing

All preprocessing scripts live under `CHARMtools/charm_preprocess/` and are exposed through the command-line entry points `CHARMtools.py` (legacy) and `cli.py` (extended). This page documents the commands that exist in the repository today and the options they actually parse.

> ℹ️ Before running any command, export `PYTHONPATH` as shown in the [Installation Guide](Installation-Guide) so both `CHARMtools` and `utils` import correctly.

## 1. Choosing an entry point

| Command | Entry point | Notes |
|---------|-------------|-------|
| `clean_leg`, `clean_splicing`, `clean_isolated`, `sep_clean`, `clean3` | `python CHARMtools.py …` | Works without importing the `obj` module, so it avoids heavy visualization dependencies. |
| `tdg2pairs`, `tdg2cif` | `python -m CHARMtools.cli …` | Requires both `CHARMtools` and `utils` on `PYTHONPATH` because it loads the object model. |

Run `python CHARMtools.py --help` or `python -m CHARMtools.cli --help` to list the available sub-commands.

## 2. Command reference

### 2.1 `clean_leg`

Remove promiscuous contacts using Tan's phantom leg method.

```bash
python CHARMtools.py clean_leg \
    -t 8 \
    -d 1000 \
    -n 15 \
    -o sample.cleaned.pairs.gz \
    raw_contacts.pairs.gz
```

| Option | Description |
|--------|-------------|
| `-t/--thread` | Number of worker processes (default 4). |
| `-d/--distance` | Maximum distance (bp) when searching for adjacent legs (default 1000). |
| `-n/--count` | Maximum number of legs allowed within the distance (default 15). |
| `-o/--output` | Output `.pairs(.gz)` file (required). |

Input and output follow the 4DN `.pairs` specification; gzip files are supported.

### 2.2 `clean_splicing`

Filter contacts that overlap annotated exons to remove splicing artifacts.

```bash
python CHARMtools.py clean_splicing \
    -r gencode.vM32.annotation.gtf \
    -t 8 \
    -o sample.no_splicing.pairs.gz \
    raw_contacts.pairs.gz
```

| Option | Description |
|--------|-------------|
| `-r/--reference` | Annotation GTF file (required). |
| `-t/--thread` | Number of worker processes (default 4). |
| `-o/--output` | Output `.pairs(.gz)` file (required). |

### 2.3 `clean_isolated`

Remove isolated contacts based on the L-0.5 distance.

```bash
python CHARMtools.py clean_isolated \
    -t 6 \
    -m 5 \
    -d 10000000 \
    -o sample.no_isolated.pairs.gz \
    raw_contacts.pairs.gz
```

| Option | Description |
|--------|-------------|
| `-t/--thread` | Number of worker processes (default 4). |
| `-m/--dense` | Minimum number of contacts within the neighborhood (default 5). |
| `-d/--distance` | L-0.5 distance window in bp (default 10,000,000). |
| `-o/--output` | Output `.pairs(.gz)` file (required). |

### 2.4 `sep_clean`

Split phased contacts, append `(mat)/(pat)` labels, and run `clean_isolated` again. Produces both `.dip.pairs` and Hickit-friendly `.pairs`.

```bash
python CHARMtools.py sep_clean \
    -n 8 \
    -m 5 \
    -d 10000000 \
    -o1 sample.dip.pairs.gz \
    -o2 sample.hickit.pairs.gz \
    raw_contacts_with_phasing.pairs.gz
```

| Option | Description |
|--------|-------------|
| `-n/--num_thread` | Worker count (string argument, default `"4"`). |
| `-m/--dense` | Same meaning as in `clean_isolated`. |
| `-d/--distance` | Same meaning as in `clean_isolated`. |
| `-o1/--output1` | Output path for the diploid (`chr(mat)` style) pairs file. |
| `-o2/--output2` | Output path for the Hickit-compatible pairs file. |

### 2.5 `clean3`

Trim 3D particles that are poorly supported by contact legs.

```bash
python CHARMtools.py clean3 \
    -i structure.3dg \
    -r sample.cleaned.pairs.gz \
    -o structure.cleaned.3dg \
    -q 0.06 \
    -d 500000
```

| Option | Description |
|--------|-------------|
| `-i/--input` | Input `.3dg`/`.xyz` file (required). |
| `-r/--reference` | Reference `.pairs(.gz)` file (required). |
| `-o/--output` | Output `.3dg` file (required). |
| `-q/--quantile` | Quantile threshold for removing particles (default stored as `0.06`, but the parser currently casts it to `int`, so only `0` or `1` take effect). |
| `-d/--distance` | Maximum genomic distance (bp) between a contact leg and a bead (default 500,000). |

> ⚠️ Because the argparse definition uses `type=int`, any fraction smaller than 1 is coerced to `0`. Adjust the script or pass `1` to remove the top 100 % of beads if you need different behavior.

### 2.6 `tdg2pairs` (extended CLI only)

Convert a `.3dg` structure into contact pairs using 3D proximity.

```bash
python -m CHARMtools.cli tdg2pairs \
    -i structure.3dg \
    -o structure.derived.pairs \
    -d 3
```

| Option | Description |
|--------|-------------|
| `-i/--input` | Input `.3dg` file (required). |
| `-o/--output` | Output `.pairs` path (required). |
| `-d/--distance` | Maximum Euclidean distance in 3D space to call a contact (default 3). |

### 2.7 `tdg2cif` (extended CLI only)

Generate a CIF file for molecular viewers.

```bash
python -m CHARMtools.cli tdg2cif \
    -i structure.3dg \
    -o structure.cif \
    -f factors.tsv \
    -g 1000000 \
    -e 1.0
```

| Option | Description |
|--------|-------------|
| `-i/--input` | Input `.3dg` file (required). |
| `-o/--output` | Output `.cif` file (required). |
| `-f/--factorB` | Optional CSV/TSV with B-factors. |
| `-g/--maxGap` | Maximum genomic gap (bp) for connecting two bins (default 1,000,000). |
| `-e/--expansion` | Scale structure coordinates by this factor (default 1.0). |

## 3. Tips and caveats

- All commands read and write files in the current working directory. Run them from `CHARMtools/` so that relative imports such as `from utils.CHARMio import …` resolve.
- The scripts expect standard 4DN `.pairs` files with comment headers; metadata is stored in `DataFrame.attrs`.
- `pybedtools`, `numpy`, `pandas`, `scipy`, and `cooltools` need to be installed before running most preprocessing steps.
- When chaining commands, keep an eye on disk space—`clean_leg`, `clean_isolated`, and `sep_clean` materialize full copies of the input file.

For troubleshooting runtime errors (e.g., `ModuleNotFoundError` or `ImportError`), see the [Troubleshooting](Troubleshooting) page.
