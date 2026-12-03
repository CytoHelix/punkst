# punkst

[English](README.md) | [简体中文](README_zh.md)

`punkst` 是一套用于高分辨率空间转录组（Spatial Transcriptomics）数据的可扩展分析工具。

`punkst` 内置了高效、灵活的像素级因子分析流程（[FICTURE](https://doi.org/10.1038/s41592-024-02415-2)）。（旧版 [ficture Python 包](https://github.com/seqscope/ficture) 仍可获取，但已不再维护。）

你可以使用 `punkst` 将原始转录本数据、细胞分割结果、形态学图像以及 `punkst` 分析结果[准备并部署到 CartoScope](https://yichen-si.github.io/punkst/workflows/deploy_carto/)（[CartoScope](https://main.cartoscope.app/summary/)）进行交互式可视化。

> **说明**：本仓库基于上游项目 [Yichen-Si/punkst](https://github.com/Yichen-Si/punkst)，在其基础上新增了 Python API 与 `pyproject.toml` 打包支持。上游完整文档请参阅 [https://Yichen-Si.github.io/punkst](https://Yichen-Si.github.io/punkst)。

## Python 接口

从源码安装会同时构建 Python 扩展模块（基于 `pybind11`）和配套的 `punkst` 可执行文件。安装前请确保已具备 Python >= 3.9、CMake >= 3.18 以及下方“源码编译前置依赖”中列出的系统编译依赖（主要是 C++17 编译器和 TBB）。

### 安装方式

**使用 `uv` 直接从 GitHub 安装（推荐）：**

```bash
# 作为依赖添加到 uv 项目
uv add "git+https://github.com/CytoHelix/punkst.git"

# 或直接安装到当前虚拟环境
uv pip install "git+https://github.com/CytoHelix/punkst.git"
```

**从本地源码克隆安装：**

```bash
git clone --recursive https://github.com/CytoHelix/punkst.git
cd punkst

# 若克隆时未加 --recursive，请先初始化子模块
git submodule update --init ext/eigen ext/clipper2

# 使用 pip 安装
python -m pip install .

# 或使用 uv 安装（本地开发调试推荐加 -e 可编辑模式）
uv pip install -e .
```

### 在内存中训练 LDA 模型

C++ LDA 模型（随机变分贝叶斯实现）直接接收“单元 × 基因（units-by-genes）”的计数矩阵，支持稠密数组以及来自 AnnData 的 SciPy 稀疏矩阵（稀疏输入在内部保持稀疏）：

```python
import punkst

# 传入 AnnData 的计数矩阵（adata.X 或 adata.layers["counts"]）
model = punkst.fit_lda(adata.X, n_topics=12, n_epochs=3, threads=4)

# 推断每个细胞的主题比例（cells × topics）
adata.obsm["X_punkst"] = model.transform(adata.X)

# 获取主题-基因权重矩阵（topics × genes）
weights = model.components_

# 导出为 pixel-decode 可用的模型 TSV 文件
model.write_model("cells.model.tsv", adata.var_names)
```

- 默认每个 epoch 会打乱样本顺序，传入 `shuffle=False` 可保持原始输入顺序。
- 在同一编译版本下，指定正整数 `seed` 并设置 `threads=1` 可获得可复现的训练结果。

### 调用文件分析流程（`punkst.run`）

`punkst.run` 可直接调用内置 `punkst` 可执行文件的所有子命令，适合串联完整的四步像素解码流程（`pts2tiles` → `tiles2hex` → `topic-model` → `pixel-decode`）：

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

- 如需使用内存中训练好的细胞模型进行像素解码，将最后一步的 `model` 参数替换为 `"cells.model.tsv"` 即可。
- 关键字参数中的下划线会自动映射为命令行连字符（例如 `hex_grid_dist=12` 对应 `--hex-grid-dist 12`）；`--in` 请写作 `in_`。
- 如需指定外部已编译好的可执行文件，可传入 `executable="/path/to/punkst"` 或设置环境变量 `PUNKST_BIN`。
- 更多细节与完整示例请参考 [Python 接口详细指南（英文）](./docs/python.md)。

## 命令行安装（CLI）

更多安装细节可查阅上游 [安装文档](https://yichen-si.github.io/punkst/install/)。

### 预编译 Linux 压缩包

上游 [GitHub Releases](https://github.com/Yichen-Si/punkst/releases) 提供了适用于 HPC 集群的 Linux 预编译包。根据机器的 CPU 指令集选择对应版本（`x86_64`、`x86_64-v3` 或 `x86_64-v4`），解压后运行：

```bash
bin/punkst --help
```

关于版本选择与验证细节，请参考 [预编译包安装说明](https://yichen-si.github.io/punkst/install/#prebuilt-linux-tarballs)。

### 源码编译前置依赖

- Git
- CMake >= 3.15（构建 Python 包需要 >= 3.18）
- C++17 编译器*（GCC >= 9、Clang / Apple Clang / MSVC，需支持 C++17 标准库）
- TBB（oneTBB）
- `libpng`（可选，默认开启，用于生成 `png` 图像）
- `libcurl`（可选，默认开启，用于支持 `http(s)` / `s3://` 远程输入）

\* Linux 平台推荐基线为 GCC 9 及以上；GCC 8 在部分环境下可能可用，但各发行版对 `std::filesystem` 的支持存在差异。

### 源码编译步骤

```bash
# 1) 克隆仓库（含子模块）
git clone --recursive https://github.com/CytoHelix/punkst.git
cd punkst

# 2) 创建并进入构建目录
mkdir build && cd build

# 3) 配置 CMake
cmake ..

# 4) 并行编译
cmake --build . --parallel
```

如果克隆时忘记加 `--recursive`，可以手动拉取子模块（Eigen 等）：

```bash
git submodule update --init
```

**常见问题：**
- **找不到 TBB**：在 Debian/Ubuntu 上执行 `sudo apt-get install libtbb-dev`，在 CentOS/RHEL 上执行 `yum install tbb-devel`，在 macOS 上执行 `brew install tbb`。若 Linux 下没有 root 权限，可参考 [oneTBB 官方指南](https://github.com/uxlfoundation/oneTBB/blob/master/INSTALL.md) 本地安装。
- **没有 `libcurl`**：远程读取 `http(s)` 和 `s3://` 由 CMake 选项 `ENABLE_REMOTE_IO` 控制（默认 `ON`）。若无需远程读取，可传入 `-DENABLE_REMOTE_IO=OFF` 关闭，本地文件功能不受影响。
- **自定义本地依赖路径**：如果 TBB 或其他依赖安装在自定义目录，可在配置时指定路径：
  ```bash
  cmake .. -DTBB_DIR=$HOME/user/opt/tbb/lib/cmake/tbb \
      -DCMAKE_PREFIX_PATH="$HOME/.local"
  ```

编译完成后，可执行文件会生成在项目根目录的 `bin/punkst`。运行以下命令验证：

```bash
bin/punkst --help
```

正常情况下会看到以 `Available Commands` 开头的命令列表。

### 使用 Docker

Docker 镜像并非总是最新版本，推荐优先使用预编译二进制包或源码编译：

```bash
docker pull philo1984/punkst:latest
```

如果机器不支持 `x86-64-v3`，请改用 `portable` 标签（运行速度可能会明显变慢）：

```bash
docker pull philo1984/punkst:portable
```

验证镜像：

```bash
docker run --rm philo1984/punkst:latest punkst --help
```
