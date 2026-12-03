"""In-memory stochastic variational Bayes LDA for unit-by-feature counts."""

from dataclasses import dataclass, field
from operator import index
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from ._lda import OnlineLDA


def _positive_int(name, value):
    value = index(value)
    if not 1 <= value <= np.iinfo(np.int32).max:
        raise ValueError(f"{name} must be a positive 32-bit integer")
    return value


def _matrix(counts):
    is_sparse = sparse.issparse(counts)
    if not is_sparse:
        counts = np.asarray(counts)
    if counts.ndim != 2 or counts.dtype.kind not in "biuf":
        raise ValueError("counts must be a two-dimensional real numeric matrix")
    if is_sparse:
        # A separate CSR container lets SciPy validate the structure without
        # modifying the caller's matrix. CSR storage can be shared.
        if counts.format != "csr":
            counts = counts.astype(np.float64, copy=False)
        counts = sparse.csr_matrix(counts, copy=False)
        counts.check_format(full_check=True)
    return counts


def _batch(counts, start, stop, order=None):
    if order is None and sparse.issparse(counts):
        offsets = counts.indptr[start:stop + 1]
        entries = slice(offsets[0], offsets[-1])
        return offsets, counts.indices[entries], counts.data[entries]
    rows = slice(start, stop) if order is None else order[start:stop]
    block = sparse.csr_matrix(counts[rows], dtype=np.float64, copy=False)
    return block.indptr, block.indices, block.data


@dataclass(frozen=True, eq=False)
class LDAModel:
    """Fitted SVB model returned by fit_lda. Feature order is positional."""

    _model: OnlineLDA = field(repr=False)
    n_topics: int
    n_features_in_: int
    _batch_size: int = field(repr=False)

    @property
    def components_(self):
        """Copy of the topic-by-feature matrix of Dirichlet parameters."""
        return self._model.components

    def write_model(self, path, feature_names):
        """Write a model TSV for pixel-decode, with names in training column order."""
        names = list(feature_names)
        if len(names) != self.n_features_in_:
            raise ValueError(f"Expected {self.n_features_in_} feature names")
        if any(not isinstance(n, str) or not n or any(c in n for c in "\t\n\r\0") for n in names):
            raise ValueError("Each feature name must be a nonempty string in a single TSV field")
        if len(set(names)) != len(names):
            raise ValueError("Feature names must be unique")
        components = self.components_
        path = Path(path)
        with TemporaryDirectory(dir=path.parent) as tmp:
            staging = Path(tmp) / "model.tsv"
            with staging.open("w", encoding="utf-8", newline="\n") as out:
                out.write("Feature\t" + "\t".join(map(str, range(self.n_topics))) + "\n")
                for name, weights in zip(names, components.T):
                    out.write(name + "\t" + "\t".join(map(str, weights)) + "\n")
            staging.replace(path)

    def transform(self, counts, *, batch_size=None):
        """Return a dense unit-by-topic array of proportions, in input row order."""
        counts = _matrix(counts)
        if counts.shape[1] != self.n_features_in_:
            raise ValueError(f"Expected {self.n_features_in_} features, got {counts.shape[1]}")
        size = self._batch_size if batch_size is None else _positive_int("batch_size", batch_size)
        result = np.empty((counts.shape[0], self.n_topics), dtype=np.float64)
        for start in range(0, counts.shape[0], size):
            stop = min(start + size, counts.shape[0])
            result[start:stop] = self._model.transform(*_batch(counts, start, stop), start)
        return result


def fit_lda(counts, n_topics, *, n_epochs=1, batch_size=512, seed=1, threads=1, shuffle=True):
    """Fit punkst SVB LDA to dense or SciPy sparse unit-by-feature counts.

    Each epoch visits all rows in shuffled order by default. A positive seed
    controls both shuffling and model initialization. Set threads=1 for
    reproducible floating-point reductions. Empty rows are supported.
    """
    counts = _matrix(counts)
    n_rows = _positive_int("number of units", counts.shape[0])
    n_features = _positive_int("number of features", counts.shape[1])
    n_topics = _positive_int("n_topics", n_topics)
    n_epochs = _positive_int("n_epochs", n_epochs)
    batch_size = _positive_int("batch_size", batch_size)
    seed = _positive_int("seed", seed)
    threads = _positive_int("threads", threads)

    rng = np.random.default_rng(seed)
    model = OnlineLDA(n_topics, n_features, n_rows, seed, threads)
    for _ in range(n_epochs):
        order = rng.permutation(n_rows) if shuffle else None
        for start in range(0, n_rows, batch_size):
            stop = min(start + batch_size, n_rows)
            model.partial_fit(*_batch(counts, start, stop, order))
    return LDAModel(model, n_topics, n_features, batch_size)
