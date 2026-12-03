#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <tbb/task_arena.h>
#include "lda.hpp"

namespace py = pybind11;

namespace {

template<typename T>
using Array = py::array_t<T, py::array::c_style | py::array::forcecast>;

// The CSR offsets may be a slice of a larger matrix. Only this minibatch
// crosses the Python/native boundary. Explicit zero counts can be skipped.
std::vector<Document> documents(const Array<int64_t>& indptr, const Array<int64_t>& indices,
                                const Array<double>& counts, int n_features) {
    const auto offsets = indptr.unchecked<1>();
    const auto ids = indices.unchecked<1>();
    const auto values = counts.unchecked<1>();
    if (offsets.size() < 2 || offsets.size() - 1 > INT_MAX || ids.size() != values.size()) {
        throw std::invalid_argument("Invalid CSR minibatch dimensions");
    }
    const int64_t base = offsets(0);
    const int64_t end = offsets(offsets.size() - 1);
    if (base < 0 || end < base || end - base != ids.size()) {
        throw std::invalid_argument("Invalid CSR minibatch offsets");
    }
    py::gil_scoped_release release;
    std::vector<Document> docs(offsets.size() - 1);
    for (py::ssize_t row = 0; row < offsets.size() - 1; ++row) {
        const int64_t start = offsets(row), stop = offsets(row + 1);
        if (stop < start || stop > end || stop - start > INT_MAX) {
            throw std::invalid_argument("Invalid CSR row length");
        }
        auto& doc = docs[row];
        doc.ids.reserve(stop - start);
        doc.cnts.reserve(stop - start);
        for (int64_t i = start - base; i < stop - base; ++i) {
            if (ids(i) < 0 || ids(i) >= n_features) {
                throw std::invalid_argument("CSR feature index outside matrix shape");
            }
            if (!std::isfinite(values(i)) || values(i) < 0.0) {
                throw std::invalid_argument("Counts must be finite and nonnegative");
            }
            if (values(i) > 0) {
                doc.ids.push_back(static_cast<uint32_t>(ids(i)));
                doc.cnts.push_back(values(i));
            }
        }
    }
    return docs;
}

class OnlineLDA {
public:
    OnlineLDA(int topics, int features, int rows, int seed, int threads)
        : arena_(threads), lda_(topics, features, seed, 0, 0, InferenceType::SVB,
                               -1., -1., -1., -1., rows) {
        lda_.set_deterministic_rng();
    }

    void partial_fit(const Array<int64_t>& indptr, const Array<int64_t>& indices,
                     const Array<double>& counts) {
        auto docs = documents(indptr, indices, counts, lda_.get_n_features());
        py::gil_scoped_release release;
        arena_.execute([&] { lda_.svb_partial_fit(docs); });
    }

    RowMajorMatrixXd transform(const Array<int64_t>& indptr, const Array<int64_t>& indices,
                               const Array<double>& counts, uint64_t first_row) {
        auto docs = documents(indptr, indices, counts, lda_.get_n_features());
        py::gil_scoped_release release;
        return arena_.execute([&] { return lda_.transform(docs, 0, first_row); });
    }

    RowMajorMatrixXd components() const { return lda_.get_model(); }

private:
    tbb::task_arena arena_;
    LatentDirichletAllocation lda_;
};

} // namespace

PYBIND11_MODULE(_lda, m) {
    py::class_<OnlineLDA>(m, "OnlineLDA")
        .def(py::init([](int topics, int features, int rows, int seed, int threads) {
            if (topics <= 0 || features <= 0 || rows <= 0 || seed <= 0 || threads <= 0) {
                throw std::invalid_argument("LDA dimensions, seed and threads must be positive");
            }
            py::gil_scoped_release release;
            return std::make_unique<OnlineLDA>(topics, features, rows, seed, threads);
        }))
        .def("partial_fit", &OnlineLDA::partial_fit)
        .def("transform", &OnlineLDA::transform)
        .def_property_readonly("components", &OnlineLDA::components);
}
