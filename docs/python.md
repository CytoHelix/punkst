# Python interface

Install from the repository root with Python 3.9 or newer and the native build dependencies. The wheel contains the LDA extension and the matching `punkst` executable. Building the wheel uses C++17, CMake 3.18 or newer, and the same system libraries as the CLI. [Source installation](install.md)

```bash
git submodule update --init ext/eigen ext/clipper2
python -m pip install .
```

## Fit an in-memory model

Run this example from the `data/` directory extracted from `examples/data/example_data.tar.gz`. The Matrix Market file stores genes in rows and cells in columns. Transpose it so each training row describes one cell.

```python
import gzip

from scipy.io import mmread
import punkst

counts = mmread("cells_dge/matrix.mtx.gz").T.tocsr()
with gzip.open("cells_dge/features.tsv.gz", "rt") as f:
    genes = [line.split("\t")[0] for line in f]

model = punkst.fit_lda(counts, n_topics=12, n_epochs=3, batch_size=512,
                       seed=1, threads=4)
proportions = model.transform(counts)       # cells × topics
weights = model.components_                # topics × genes
model.write_model("cells.model.tsv", genes)
```

`fit_lda` uses the native stochastic variational Bayes implementation. It accepts a dense array or a SciPy sparse matrix of finite, nonnegative counts. Sparse inputs stay sparse. With AnnData, pass the count matrix from `adata.X` or `adata.layers["counts"]`, and use `adata.var_names` as the feature names. The training corpus size is the number of input rows. Each epoch visits every row and shuffles their order by default. Pass `shuffle=False` to keep the supplied order. A fixed positive seed and `threads=1` give reproducible training on the same build.

`model.transform(new_counts)` returns topic proportions in input row order. Supply the same genes in the same column order used for training. An empty row receives uniform proportions. The optional `batch_size` limits the number of units converted to native documents at once. `model.components_` returns a copy of the topic-by-gene Dirichlet parameters. The TSV written by `write_model` uses the feature-by-topic layout consumed by `pixel-decode`.

## Run the file workflow

This example trains on hexagons from the same example dataset and writes the pixel assignments and their index under `out/`.

```python
from pathlib import Path
import punkst

out = Path("out")
out.mkdir(exist_ok=True)
common = dict(threads=4, temp_dir=out / "tmp")
columns = dict(icol_x=0, icol_y=1, icol_feature=2)
tiles = dict(in_tsv=out / "tiles.tsv", in_index=out / "tiles.index")
genes = out / "tiles.features.tsv"

punkst.run("pts2tiles", in_tsv="transcripts.tsv.gz", out_prefix=out / "tiles",
           skip=1, tile_size=500, icol_int=3, **columns, **common)
punkst.run("tiles2hex", **tiles, feature_dict=genes, out=out / "hex.txt",
           icol_int=3, hex_grid_dist=12, randomize=True, seed=1, **columns, **common)
punkst.run("topic-model", in_data=out / "hex.txt", in_meta=out / "hex.json",
           features=genes, n_topics=12, n_epochs=3, threads=4, seed=1,
           out_prefix=out / "hex", transform=True)
punkst.run("pixel-decode", **tiles, model=out / "hex.model.tsv",
           out_pref=out / "pixels", output_binary=True, hex_grid_dist=12,
           n_moves=2, pixel_res=0.5, icol_val=3, seed=1, **columns, **common)
```

To decode with the cell model trained in memory, pass `model="cells.model.tsv"` to the last call. See the [pixel decoding options](modules/pixel-decode.md) for single-molecule and feature-specific output.

`run` accepts every subcommand supported by its executable. Keyword underscores map to CLI dashes, so `hex_grid_dist=12` passes `--hex-grid-dist 12`. Use `in_` for `--in`. A list or tuple supplies multiple values, `True` adds a flag, and `False` or `None` omits it. Pass literal arguments positionally for exact CLI spelling. Paths and regexes are passed directly as separate arguments.

Logs stream by default. For example, `punkst.run("tiles2hex", "--help", capture_output=True).stderr` returns the help text. A nonzero exit raises `subprocess.CalledProcessError`. Supply `executable="/path/to/punkst"` or set `PUNKST_BIN` to use an existing build.
