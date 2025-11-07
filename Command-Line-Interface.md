# Command Line Interface

CHARMtools ships a small collection of preprocessing utilities in `charm_preprocess/`. They are exposed through two entry points:

- `python CHARMtools.py <command> [options]` – legacy CLI that loads only the cleaning scripts (recommended for `clean_leg`, `clean_splicing`, `clean_isolated`, `sep_clean`, `clean3`)
- `python -m CHARMtools.cli <command> [options]` – extended CLI that adds structure conversion commands (`tdg2pairs`, `tdg2cif`)

> ℹ️ Set `PYTHONPATH` to include both `/path/to/CHARMtools` and `/path/to/CHARMtools/CHARMtools` before running any command. See the [Installation Guide](Installation-Guide) for the exact exports.

## 1. Getting help

```bash
cd /path/to/CHARMtools/CHARMtools
python CHARMtools.py --help
python CHARMtools.py clean_leg -h

PYTHONPATH="/path/to/CHARMtools:/path/to/CHARMtools/CHARMtools:$PYTHONPATH" \
python -m CHARMtools.cli --help
```

`argparse` prints the same option set that the scripts actually parse, so treat the help output as the source of truth.

## 2. Supported commands

| Command | Entry point | Purpose | Key options |
|---------|-------------|---------|-------------|
| `clean_leg` | `CHARMtools.py` | Remove promiscuous contacts using the phantom-leg method. | `-t/--thread`, `-d/--distance`, `-n/--count`, `-o/--output` |
| `clean_splicing` | `CHARMtools.py` | Filter contacts overlapping annotated exons. | `-r/--reference`, `-t/--thread`, `-o/--output` |
| `clean_isolated` | `CHARMtools.py` | Drop isolated contacts within an L-0.5 radius. | `-t/--thread`, `-m/--dense`, `-d/--distance`, `-o/--output` |
| `sep_clean` | `CHARMtools.py` | Assign `(mat)/(pat)` labels, split phased contacts, re-run isolation filtering. | `-n/--num_thread`, `-m/--dense`, `-d/--distance`, `-o1/--output1`, `-o2/--output2` |
| `clean3` | `CHARMtools.py` | Remove poorly supported 3D beads using `.pairs` evidence. | `-i/--input`, `-r/--reference`, `-o/--output`, `-q/--quantile`, `-d/--distance` |
| `tdg2pairs` | `-m CHARMtools.cli` | Convert a `.3dg` structure into contact pairs via KD-tree lookups. | `-i/--input`, `-o/--output`, `-d/--distance` |
| `tdg2cif` | `-m CHARMtools.cli` | Export a `.3dg` structure to CIF for visualization. | `-i/--input`, `-o/--output`, `-f/--factorB`, `-g/--maxGap`, `-e/--expansion` |

Detailed explanations and example invocations for each command live in the [Data Preprocessing](Data-Preprocessing) page.

## 3. Example workflows

### Clean a `.pairs` file

```bash
python CHARMtools.py clean_leg \
    -t 8 -d 1000 -n 15 \
    -o sample.clean_leg.pairs.gz \
    sample.raw.pairs.gz

python CHARMtools.py clean_isolated \
    -t 8 -m 5 -d 10000000 \
    -o sample.clean_isolated.pairs.gz \
    sample.clean_leg.pairs.gz
```

### Convert a structure into pairs and CIF

```bash
PYTHONPATH="/path/to/CHARMtools:/path/to/CHARMtools/CHARMtools:$PYTHONPATH" \
python -m CHARMtools.cli tdg2pairs \
    -i structure.3dg \
    -o structure.derived.pairs \
    -d 3

PYTHONPATH="/path/to/CHARMtools:/path/to/CHARMtools/CHARMtools:$PYTHONPATH" \
python -m CHARMtools.cli tdg2cif \
    -i structure.3dg \
    -o structure.cif
```

## 4. File expectations

- `.pairs` inputs follow the 4DN standard: comment headers, tab-delimited columns, and optional `phase_probXX` values used by `sep_clean`.
- `.3dg` structures must provide five columns (`chrom`, `pos`, `x`, `y`, `z`). `clean3`, `tdg2pairs`, and `tdg2cif` read them via `utils.CHARMio`.
- Outputs preserve metadata stored in `DataFrame.attrs` (e.g., sample name, comments) where applicable.

## 5. Troubleshooting CLI runs

- **`ModuleNotFoundError: utils` or `obj`** – export both `PYTHONPATH` entries before running the command.
- **`ImportError: attempted relative import beyond top-level package`** – indicates that the script was executed from a directory outside `CHARMtools`. Change into `CHARMtools/CHARMtools` first.
- **`cooltools`/`pybedtools` missing** – install the dependencies listed in the Installation Guide; several preprocessing modules import them at import time.
- **`clean3` removes too many/few beads** – the current parser casts `-q/--quantile` to `int`. Adjust the script or pass `0`/`1` accordingly.

For runtime failures not covered here, head over to [Troubleshooting](Troubleshooting).
