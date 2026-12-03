# punkst

[English](README.md) | [简体中文](README_zh.md)

`punkst` is an ongoing effort to implement scalable tools for analyzing high resolution spatial transcriptomics data.

`punkst` includes a pipeline for efficient pixel level factor analysis ([FICTURE](https://doi.org/10.1038/s41592-024-02415-2)) with improved efficiency and flexibility. ([Previous python package](https://github.com/seqscope/ficture) is still available but is no longer maintained)

You can use `punkst` to [prepare your data for visualization](https://yichen-si.github.io/punkst/workflows/deploy_carto/) on [CartoScope](https://main.cartoscope.app/summary/), including raw transcript data, segmented cells, morphology images, and `punkst` analysis results.

Documentation: [https://Yichen-Si.github.io/punkst](https://Yichen-Si.github.io/punkst)

## Python

Installing from a source checkout builds the Python package and its bundled executable. Install the native build prerequisites listed below first.

```bash
git submodule update --init ext/eigen ext/clipper2
python -m pip install .
```

The C++ LDA model accepts a units-by-genes count matrix, including a SciPy sparse matrix from AnnData.

```python
import punkst

model = punkst.fit_lda(adata.X, n_topics=12, n_epochs=3, threads=4)
adata.obsm["X_punkst"] = model.transform(adata.X)
model.write_model("cells.model.tsv", adata.var_names)
```

Use `punkst.run("pixel-decode", ...)` to project the model onto transcripts. The [Python interface guide](docs/python.md) includes a runnable example with the bundled data and the four-stage file workflow.

## Installation
See more details in [install page](https://yichen-si.github.io/punkst/install/).

If you have difficulty installing, let us known (by opening an issue). You can also try Docker (see below), but the Docker image is not always up to date.

### Prebuilt Linux Tarballs

Linux tarballs for HPC clusters are attached to [GitHub Releases](https://github.com/Yichen-Si/punkst/releases). Download the build with CPU features matching your machine (`x86_64`, `x86_64-v3`, or `x86_64-v4`), unpack it, and run:

```bash
bin/punkst --help
```
See the [installation documentation](https://yichen-si.github.io/punkst/install/#prebuilt-linux-tarballs) for details on choosing the right build and verifying the installation.

### Building from Source

**Prerequisites**

- Git
- CMake >= 3.15
- C++17 compiler* (GCC >= 9, Clang/Apple Clang/MSVC with C++17 standard library support)
- TBB
- libpng (optional; enabled by default for generating `png` images)
- libcurl (optional; enabled by default for `http(s)` / `s3://` input support)

*GCC 9 or newer is the supported Linux baseline. GCC 8 may work in some environments, but older `std::filesystem` support varies across distributions.

```bash
# 1) Clone the repository
git clone --recursive https://github.com/Yichen-Si/punkst.git
cd punkst
# 2) Create and enter a build directory
mkdir build && cd build
# 3) Configure
cmake ..
# 4) Build
cmake --build . --parallel # or make
```

If you did not clone the submodule (Eigen) initially, you can do
```bash
git submodule update --init
```

If TBB is not found, you can install it by `sudo apt-get install libtbb-dev` or `yum install tbb-devel` on linux and `brew install tbb` on macOS. If you don't have root access on linux, you can [install oneTBB](https://github.com/uxlfoundation/oneTBB/blob/master/INSTALL.md) locally.

Remote readers for `http(s)` and `s3://` inputs are controlled by the CMake option `ENABLE_REMOTE_IO` (default `ON`). It requires libcurl at configure/build time, set `-DENABLE_REMOTE_IO=OFF` to build without libcurl; local-file input still works, but remote URL input is disabled

If you installed some dependencies locally, you might need to specify their paths like

```bash
cmake .. -DTBB_DIR=$HOME/user/opt/tbb/lib/cmake/tbb \
    -DCMAKE_PREFIX_PATH="$HOME/.local"
```


The `punkst` binary will be placed in `bin/` under the project root.

Verify the Build

```bash
punkst/bin/punkst --help
```

You should see a message starting with
```
Available Commands
The following commands are available:
```

### Using Docker

The docker image is not often up to date, we recommend using the prebuilt binaries or building from source.

```bash
docker pull philo1984/punkst:latest
```
If your machine does not support `x86-64-v3`, use the `portable` tag instead (but it may be significantly slower):
```bash
docker pull philo1984/punkst:portable
```

Viirfy the installation:

```bash
docker run --rm philo1984/punkst:latest punkst --help
```
