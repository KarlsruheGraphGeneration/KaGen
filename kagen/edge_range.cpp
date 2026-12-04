#include "kagen/kagen.h"

#include <cassert>
#include <memory>

namespace kagen {

EdgeRange::EdgeRange(const Edgelist& edgelist) noexcept : edgelist_(std::addressof(edgelist)) {}

EdgeRange::EdgeRange(const XadjArray& xadj, const AdjncyArray& adjncy, const VertexRange vertex_range) noexcept
    : xadj_(std::addressof(xadj)),
      adjncy_(std::addressof(adjncy)),
      vertex_base_(vertex_range.first) {}

EdgeRange::EdgeRange(const Graph& graph) noexcept
    : EdgeRange(
          graph.representation == GraphRepresentation::EDGE_LIST
              ? EdgeRange(graph.edges)
              : EdgeRange(graph.xadj, graph.adjncy, graph.vertex_range)) {}

EdgeRange Graph::Edges() const& noexcept {
    return EdgeRange(*this);
}

EdgeRange::iterator EdgeRange::make_iterator() const noexcept {
    iterator it;
    it.edgelist_    = edgelist_;
    it.xadj_        = xadj_;
    it.adjncy_      = adjncy_;
    it.vertex_base_ = vertex_base_;
    return it;
}

EdgeRange::iterator EdgeRange::begin() const noexcept {
    iterator it = make_iterator();
    if (xadj_ != nullptr) {
        it.off_ = xadj_->empty() ? 0 : xadj_->front();
        it.skip_empty_csr_vertices();
    }
    return it;
}

EdgeRange::iterator EdgeRange::end() const noexcept {
    iterator it = make_iterator();
    if (xadj_ != nullptr) {
        // Canonical end state, also reached by skip_empty_csr_vertices().
        it.u_   = xadj_->empty() ? 0 : xadj_->size() - 1;
        it.off_ = adjncy_->size();
    } else if (edgelist_ != nullptr) {
        it.off_ = edgelist_->size();
    }
    return it;
}

std::size_t EdgeRange::size() const noexcept {
    if (edgelist_ != nullptr) {
        return edgelist_->size();
    }
    return adjncy_ != nullptr ? adjncy_->size() : 0;
}

bool EdgeRange::empty() const noexcept {
    return size() == 0;
}

std::size_t EdgeRange::iterator::edge_index() const noexcept {
    return off_;
}

EdgeRange::iterator::reference EdgeRange::iterator::operator*() const noexcept {
    if (edgelist_ != nullptr) {
        assert(off_ < edgelist_->size());
        return (*edgelist_)[off_];
    }
    assert(xadj_ != nullptr && off_ < adjncy_->size());
    return {static_cast<Vertex>(u_) + vertex_base_, (*adjncy_)[off_]};
}

EdgeRange::iterator& EdgeRange::iterator::operator++() noexcept {
    ++off_;
    if (xadj_ != nullptr) {
        skip_empty_csr_vertices();
    }
    return *this;
}

EdgeRange::iterator EdgeRange::iterator::operator++(int) noexcept {
    iterator tmp = *this;
    ++(*this);
    return tmp;
}

bool EdgeRange::iterator::operator==(const iterator& other) const noexcept {
    // Iterators over different arrays never compare equal; u_ is determined by off_ within one CSR graph.
    return edgelist_ == other.edgelist_ && xadj_ == other.xadj_ && adjncy_ == other.adjncy_ && off_ == other.off_;
}

bool EdgeRange::iterator::operator!=(const iterator& other) const noexcept {
    return !(*this == other);
}

void EdgeRange::iterator::skip_empty_csr_vertices() noexcept {
    // Advance u_ to the vertex owning off_, skipping vertices without edges; normalize to end() when done.
    const auto&       xadj    = *xadj_;
    const std::size_t n_local = xadj.empty() ? 0 : xadj.size() - 1;
    while (u_ < n_local && off_ >= xadj[u_ + 1]) {
        ++u_;
    }
    if (u_ >= n_local) {
        u_   = n_local;
        off_ = adjncy_->size();
    }
}

} // namespace kagen
