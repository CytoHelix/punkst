import json
import subprocess

import numpy as np
import pytest
from scipy import sparse

import punkst


COUNTS = np.array([[20, 3, 0], [18, 2, 1], [0, 0, 0], [0, 2, 19], [1, 1, 22]])


def test_sparse_fit_and_transform():
    options = dict(n_topics=2, n_epochs=4, batch_size=2, seed=19)
    dense = punkst.fit_lda(COUNTS, **options)
    counts = sparse.csr_matrix(COUNTS)
    counts.indices = counts.indices.astype(np.int64)
    counts.indptr = counts.indptr.astype(np.int64)
    model = punkst.fit_lda(counts, **options)
    np.testing.assert_array_equal(model.components_, dense.components_)
    assert model.components_.shape == (2, 3)
    proportions = model.transform(counts, batch_size=1)
    np.testing.assert_allclose(proportions, dense.transform(COUNTS, batch_size=5))
    np.testing.assert_allclose(proportions.sum(axis=1), 1)
    np.testing.assert_allclose(proportions[2], [0.5, 0.5])
    assert proportions[0].argmax() != proportions[-1].argmax()
    assert model.transform(counts[:0]).shape == (0, 2)


def test_sparse_storage_and_empty_rows(monkeypatch):
    # Large feature space, unsorted duplicate indices and an explicit zero.
    n_features = 30_000
    coo = sparse.coo_matrix(([3., 2., 1., 0.], ([0, 0, 0, 1], [8, 4, 8, 7])),
                            shape=(3, n_features))

    def forbid_dense(*args, **kwargs):
        pytest.fail("A sparse count matrix was densified")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", forbid_dense)
    model = punkst.fit_lda(coo, 3, threads=2, shuffle=False)
    proportions = model.transform(coo.tocsc())
    np.testing.assert_allclose(proportions.sum(axis=1), 1)
    np.testing.assert_allclose(proportions[1:], 1 / 3)


@pytest.mark.parametrize("bad", [-1, np.inf, np.nan])
def test_invalid_counts(bad):
    with pytest.raises(ValueError, match="finite and nonnegative"):
        punkst.fit_lda(sparse.csr_matrix([[0., 1.], [bad, 0.]]), 2, batch_size=1)


def test_shape_and_options(tmp_path):
    with pytest.raises(ValueError):
        punkst.fit_lda(COUNTS.ravel(), 2)
    with pytest.raises(ValueError):
        punkst.fit_lda(COUNTS, 2, batch_size=0)
    model = punkst.fit_lda(COUNTS, 2)
    with pytest.raises(ValueError, match="features"):
        model.transform(COUNTS[:, :2])
    with pytest.raises(ValueError, match="unique"):
        model.write_model(tmp_path / "model.tsv", ["a", "b", "a"])


def test_file_workflow(tmp_path):
    transcripts = tmp_path / "transcript counts.tsv"
    with transcripts.open("w") as f:
        f.write("x\ty\tgene\tcount\n")
        for y in range(12):
            for x in range(12):
                f.write(f"{x}\t{y}\t{'abc'[(x + y) % 3]}\t4\n")
    out = tmp_path / "tiles"
    columns = dict(icol_x=0, icol_y=1, icol_feature=2)
    options = dict(temp_dir=tmp_path / "tmp", threads=1, capture_output=True)
    punkst.run("pts2tiles", in_tsv=transcripts, out_prefix=out, skip=1, tile_size=20,
               icol_int=[3], **columns, **options)
    tiles = dict(in_tsv=out.with_suffix(".tsv"), in_index=out.with_suffix(".index"))
    features = out.with_suffix(".features.tsv")
    punkst.run("tiles2hex", **tiles, feature_dict=features, icol_int=3, hex_grid_dist=3,
               randomize=True, seed=1, out=tmp_path / "hex.txt", **columns, **options)
    meta = tmp_path / "hex.json"
    metadata = json.loads(meta.read_text())
    assert metadata["n_units"] > 1
    punkst.run("topic-model", in_data=tmp_path / "hex.txt", in_meta=meta, features=features,
               n_topics=2, threads=1, seed=1, min_count_train=1, out_prefix=tmp_path / "hex",
               transform=True, reproducible_init=True, capture_output=True)
    assert (tmp_path / "hex.results.tsv").stat().st_size > 0

    # Compare against the full-precision CLI state with identical row order.
    counts = np.zeros((metadata["n_units"], metadata["n_features"]))
    for i, line in enumerate((tmp_path / "hex.txt").read_text().splitlines()):
        for entry in line.split("\t")[5:]:
            feature, count = map(int, entry.split())
            counts[i, feature] = count
    state = (tmp_path / "hex.state.tsv").read_text().splitlines()
    weights = [line.split("\t")[4:] for line in state if line.startswith("feature\t")]
    fitted = punkst.fit_lda(counts, 2, seed=1, shuffle=False)
    np.testing.assert_allclose(fitted.components_, np.asarray(weights, dtype=float).T,
                               rtol=1e-12, atol=1e-12)

    # Pass an in-memory model through the actual C++ pixel decoder.
    model = punkst.fit_lda(COUNTS, 2)
    model_path = tmp_path / "python.model.tsv"
    model.write_model(model_path, ["a", "b", "c"])
    exported = np.loadtxt(model_path, skiprows=1, usecols=(1, 2))
    np.testing.assert_array_equal(exported.T, model.components_)
    punkst.run("pixel-decode", **tiles, model=model_path, out_pref=tmp_path / "pixels",
               icol_val=3, hex_grid_dist=3, n_moves=2, min_init_count=1, top_k=2,
               pixel_res=1, output_binary=True, seed=1, **columns, **options)
    assert (tmp_path / "pixels.bin").stat().st_size > 0
    assert (tmp_path / "pixels.index").stat().st_size > 0


def test_cli_errors():
    with pytest.raises(subprocess.CalledProcessError) as error:
        punkst.run("unknown-command", capture_output=True)
    assert "Unknown command" in error.value.stderr
