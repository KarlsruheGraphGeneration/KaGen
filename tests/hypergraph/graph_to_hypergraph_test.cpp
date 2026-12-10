#include "kagen/generators/generator.h"
#include "kagen/kagen.h"
#include "kagen/tools/graph_to_hypergraph.h"
#include "kagen/tools/validator.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include "gather.h"
#include "hypergraph/utils.h"
#include <algorithm>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace kagen {
namespace {
using testing::ExpandedHypergraph;
using testing::GatherHypergraph;

//
// Small test graph: 0 - 1, 0 - 2, 1 - 2, 2 - 3, 3 - 4, self-loop at 4; vertex 5 is isolated.
// Edge {u, v} has weight 10 * u + v + 1, vertex v has weight 100 + v.
//
constexpr SInt kNumVertices = 6;
constexpr SInt kSeed        = 1;

const std::vector<std::pair<SInt, SInt>> kEdges = {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {3, 4}, {4, 4}};

SSInt EdgeWeight(const SInt u, const SInt v) {
    return static_cast<SSInt>(10 * std::min(u, v) + std::max(u, v) + 1);
}

VertexRange LocalVertexRange(const SInt n) {
    PEID rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    return {rank * n / size, (rank + 1) * n / size};
}

Graph BuildLocalGraph(const GraphRepresentation representation, const bool weighted) {
    Graph graph;
    graph.vertex_range       = LocalVertexRange(kNumVertices);
    graph.representation     = representation;
    const auto [first, last] = graph.vertex_range;

    Edgelist edges;
    for (const auto& [u, v]: kEdges) {
        if (u >= first && u < last) {
            edges.emplace_back(u, v);
        }
        if (u != v && v >= first && v < last) {
            edges.emplace_back(v, u);
        }
    }
    // Unsorted input: the transformation has to sort the adjacency (together with the weights)
    std::sort(edges.begin(), edges.end(), [](const auto& lhs, const auto& rhs) { return lhs.second > rhs.second; });

    EdgeWeights edge_weights;
    if (weighted) {
        for (const auto& [u, v]: edges) {
            edge_weights.push_back(EdgeWeight(u, v));
        }
        for (SInt u = first; u < last; ++u) {
            graph.vertex_weights.push_back(static_cast<SSInt>(100 + u));
        }
    }

    if (representation == GraphRepresentation::EDGE_LIST) {
        graph.edges        = std::move(edges);
        graph.edge_weights = std::move(edge_weights);
        return graph;
    }

    graph.xadj.assign(last - first + 1, 0);
    for (const auto& [u, v]: edges) {
        ++graph.xadj[u - first + 1];
    }
    std::partial_sum(graph.xadj.begin(), graph.xadj.end(), graph.xadj.begin());
    graph.adjncy.resize(edges.size());
    graph.edge_weights.resize(edge_weights.size());
    std::vector<SInt> pos(graph.xadj.begin(), graph.xadj.end() - 1);
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const SInt slot    = pos[edges[e].first - first]++;
        graph.adjncy[slot] = edges[e].second;
        if (weighted) {
            graph.edge_weights[slot] = edge_weights[e];
        }
    }
    return graph;
}

std::vector<SSInt> AllgatherWeights(const std::vector<SSInt>& local) {
    PEID size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    const int        count = static_cast<int>(local.size());
    std::vector<int> counts(size), displs(size);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::exclusive_scan(counts.begin(), counts.end(), displs.begin(), 0);

    std::vector<SSInt> global(displs.back() + counts.back());
    MPI_Allgatherv(
        local.data(), count, KAGEN_MPI_SSINT, global.data(), counts.data(), displs.data(), KAGEN_MPI_SSINT,
        MPI_COMM_WORLD);
    return global;
}

SInt GlobalNumberOfVertices(const Hypergraph& hypergraph) {
    SInt n = hypergraph.NumberOfLocalVertices();
    MPI_Allreduce(MPI_IN_PLACE, &n, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
    return n;
}

//
// Reference models that depend on the ownership of edges. `edges` is a global edge list that contains both
// directions of every edge, sorted by (u, v); the owned edges, in ascending (owner, neighbor) order, are the nets of
// the edge model and the hypervertices of the dual model.
//
std::vector<std::pair<SInt, SInt>> OwnedEdges(const Edgelist& edges, const SInt seed) {
    std::vector<std::pair<SInt, SInt>> owned_edges; // (owner, neighbor)
    for (const auto& [u, v]: edges) {
        if (u != v && HypergraphModelEdgeOwner(u, v, seed) == u) {
            owned_edges.emplace_back(u, v);
        }
    }
    return owned_edges;
}

ExpandedHypergraph BuildReferenceEdgeModel(const Edgelist& edges, const SInt seed) {
    ExpandedHypergraph nets;
    for (const auto& [u, v]: OwnedEdges(edges, seed)) {
        nets.push_back({std::min(u, v), std::max(u, v)});
    }
    return nets;
}

struct ReferenceDual {
    ExpandedHypergraph                 nets;
    std::vector<std::pair<SInt, SInt>> hypervertices; // (owner, neighbor)
};

ReferenceDual BuildReferenceDual(const Edgelist& edges, const SInt n, const SInt seed) {
    ReferenceDual reference;
    reference.hypervertices = OwnedEdges(edges, seed);

    std::vector<std::vector<SInt>> nets(n);
    for (const auto& [u, v]: edges) {
        if (u == v) {
            continue;
        }
        const SInt owner = HypergraphModelEdgeOwner(u, v, seed);
        const auto edge  = std::make_pair(owner, owner == u ? v : u);
        nets[u].push_back(
            std::lower_bound(reference.hypervertices.begin(), reference.hypervertices.end(), edge)
            - reference.hypervertices.begin());
    }
    for (auto& net: nets) {
        std::sort(net.begin(), net.end());
        if (!net.empty()) {
            reference.nets.push_back(std::move(net));
        }
    }
    return reference;
}

struct ExpectedHypergraph {
    SInt               num_vertices;
    ExpandedHypergraph nets;
    std::vector<SSInt> net_weights;
    std::vector<SSInt> vertex_weights;
};

void ExpectTransformation(
    const HypergraphModel model, const HypergraphNetWeights net_weights, const bool weighted,
    const ExpectedHypergraph& expected) {
    for (const auto representation: {GraphRepresentation::EDGE_LIST, GraphRepresentation::CSR}) {
        SCOPED_TRACE(::testing::Message() << "representation: " << representation);

        const Hypergraph hypergraph = TransformGraphToHypergraph(
            BuildLocalGraph(representation, weighted), model, net_weights, kSeed, MPI_COMM_WORLD);

        EXPECT_EQ(GlobalNumberOfVertices(hypergraph), expected.num_vertices);
        EXPECT_EQ(GatherHypergraph(hypergraph), expected.nets);
        EXPECT_EQ(AllgatherWeights(hypergraph.hyperedge_weights), expected.net_weights);
        EXPECT_EQ(AllgatherWeights(hypergraph.vertex_weights), expected.vertex_weights);
        EXPECT_TRUE(ValidateHypergraph(hypergraph, true, MPI_COMM_WORLD));
    }
}

//! Both directions of the edges of the small test graph, sorted by (u, v).
Edgelist SmallGraphEdges() {
    Edgelist edges;
    for (const auto& [u, v]: kEdges) {
        edges.emplace_back(u, v);
        edges.emplace_back(v, u);
    }
    std::sort(edges.begin(), edges.end());
    return edges;
}

// Expected edge model of the small test graph: nets follow the hash-based ownership of the edges
ExpectedHypergraph ExpectedEdgeModel(const bool edge_weights_as_net_weights) {
    ExpectedHypergraph expected{kNumVertices, BuildReferenceEdgeModel(SmallGraphEdges(), kSeed), {}, {}};
    if (edge_weights_as_net_weights) {
        for (const auto& net: expected.nets) {
            expected.net_weights.push_back(EdgeWeight(net[0], net[1]));
        }
    }
    expected.vertex_weights = {100, 101, 102, 103, 104, 105};
    return expected;
}

TEST(GraphToHypergraph, EdgeModel) {
    const ExpectedHypergraph expected = ExpectedEdgeModel(true);
    ASSERT_EQ(expected.nets.size(), 5);
    ExpectTransformation(HypergraphModel::EDGE, HypergraphNetWeights::DEFAULT, true, expected);
}

TEST(GraphToHypergraph, EdgeModelWithUnitNetWeights) {
    ExpectTransformation(HypergraphModel::EDGE, HypergraphNetWeights::UNIT, true, ExpectedEdgeModel(false));
}

TEST(GraphToHypergraph, NeighborhoodModel) {
    ExpectTransformation(
        HypergraphModel::NEIGHBORHOOD, HypergraphNetWeights::DEFAULT, true,
        {6, {{0, 1, 2}, {0, 1, 2}, {0, 1, 2, 3}, {2, 3, 4}, {3, 4}, {5}}, {}, {100, 101, 102, 103, 104, 105}});
}

TEST(GraphToHypergraph, NeighborhoodModelWithDegreeNetWeights) {
    ExpectTransformation(
        HypergraphModel::NEIGHBORHOOD, HypergraphNetWeights::DEGREE, false,
        {6, {{0, 1, 2}, {0, 1, 2}, {0, 1, 2, 3}, {2, 3, 4}, {3, 4}, {5}}, {2, 2, 3, 2, 1, 0}, {}});
}

TEST(GraphToHypergraph, OpenNeighborhoodModel) {
    ExpectTransformation(
        HypergraphModel::OPEN_NEIGHBORHOOD, HypergraphNetWeights::DEGREE, false,
        {6, {{1, 2}, {0, 2}, {0, 1, 3}, {2, 4}, {3}}, {2, 2, 3, 2, 1}, {}});
}

// Expected dual model of the small test graph: IDs follow the hash-based ownership of the edges
ExpectedHypergraph ExpectedDual(const bool weighted, const bool degree_net_weights) {
    const ReferenceDual reference = BuildReferenceDual(SmallGraphEdges(), kNumVertices, kSeed);

    ExpectedHypergraph expected{reference.hypervertices.size(), reference.nets, {}, {}};
    if (degree_net_weights) {
        expected.net_weights = {2, 2, 3, 2, 1};
    } else if (weighted) {
        expected.net_weights = {100, 101, 102, 103, 104};
    }
    if (weighted) {
        for (const auto& [u, v]: reference.hypervertices) {
            expected.vertex_weights.push_back(EdgeWeight(u, v));
        }
    }
    return expected;
}

TEST(GraphToHypergraph, DualModel) {
    const ExpectedHypergraph expected = ExpectedDual(true, false);
    ASSERT_EQ(expected.num_vertices, 5);
    ASSERT_EQ(expected.nets.size(), 5);
    ExpectTransformation(HypergraphModel::DUAL, HypergraphNetWeights::DEFAULT, true, expected);
}

TEST(GraphToHypergraph, DualModelWithDegreeNetWeights) {
    ExpectTransformation(HypergraphModel::DUAL, HypergraphNetWeights::DEGREE, false, ExpectedDual(false, true));
}

TEST(GraphToHypergraph, HypergraphModelEdgeOwnerIsSymmetricAndBalanced) {
    SInt num_owned_by_lower = 0;
    for (SInt u = 0; u < 100; ++u) {
        for (SInt v = u + 1; v < 100; ++v) {
            const SInt owner = HypergraphModelEdgeOwner(u, v, kSeed);
            ASSERT_EQ(owner, HypergraphModelEdgeOwner(v, u, kSeed));
            ASSERT_TRUE(owner == u || owner == v);
            num_owned_by_lower += owner == u;
        }
    }
    // 4950 edges: the lower endpoint should own about half of them
    EXPECT_GT(num_owned_by_lower, 2300);
    EXPECT_LT(num_owned_by_lower, 2650);
}

TEST(GraphToHypergraph, DualModelRejectsMissingReverseEdge) {
    PEID size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size > 1) {
        GTEST_SKIP() << "only the PE of the incomplete edge detects it";
    }

    Graph graph;
    graph.vertex_range   = {0, 3};
    graph.representation = GraphRepresentation::EDGE_LIST;
    graph.edges          = {{0, 1}, {0, 2}, {2, 0}};
    EXPECT_THROW(
        TransformGraphToHypergraph(
            std::move(graph), HypergraphModel::DUAL, HypergraphNetWeights::DEFAULT, kSeed, MPI_COMM_WORLD),
        std::runtime_error);
}

//
// Generated graphs: compare against a reference built from the gathered graph.
//
ExpandedHypergraph ReferenceModel(const Graph& local_graph, const HypergraphModel model, const SInt seed) {
    Graph global_graph = testing::GatherEdgeLists(local_graph);
    auto& edges        = global_graph.edges;
    std::sort(edges.begin(), edges.end());

    SInt n = local_graph.NumberOfLocalVertices();
    MPI_Allreduce(MPI_IN_PLACE, &n, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);

    std::vector<std::vector<SInt>> adjacency(n);
    for (const auto& [u, v]: edges) {
        if (u != v) {
            adjacency[u].push_back(v);
        }
    }

    ExpandedHypergraph nets;
    switch (model) {
        case HypergraphModel::EDGE:
            nets = BuildReferenceEdgeModel(edges, seed);
            break;

        case HypergraphModel::NEIGHBORHOOD:
        case HypergraphModel::OPEN_NEIGHBORHOOD:
            for (SInt v = 0; v < n; ++v) {
                auto net = adjacency[v];
                if (model == HypergraphModel::NEIGHBORHOOD) {
                    net.push_back(v);
                }
                std::sort(net.begin(), net.end());
                if (!net.empty()) {
                    nets.push_back(std::move(net));
                }
            }
            break;

        case HypergraphModel::DUAL:
            nets = BuildReferenceDual(edges, n, seed).nets;
            break;

        case HypergraphModel::NONE:
            break;
    }
    return nets;
}

class GeneratedGraphToHypergraph : public ::testing::TestWithParam<std::tuple<std::string, HypergraphModel>> {};

TEST_P(GeneratedGraphToHypergraph, MatchesReference) {
    const auto& [options, model] = GetParam();

    KaGen      generator(MPI_COMM_WORLD);
    const auto graph = generator.GenerateFromOptionString(options);

    // The seed determines both the graph and the ownership of edges in the edge and dual models
    std::stringstream model_options;
    model_options << options << ";hypergraph_model=" << model;
    const auto hypergraph = generator.GenerateHypergraphFromOptionString(model_options.str());

    const SInt seed = std::stoull(options.substr(options.find("seed=") + 5));
    EXPECT_EQ(GatherHypergraph(hypergraph), ReferenceModel(graph, model, seed));
    EXPECT_TRUE(ValidateHypergraph(hypergraph, true, MPI_COMM_WORLD));
}

INSTANTIATE_TEST_SUITE_P(
    GraphToHypergraph, GeneratedGraphToHypergraph,
    ::testing::Combine(
        ::testing::Values(
            "rgg2d;n=512;r=0.05;seed=1", "rhg;n=512;d=8;gamma=2.8;seed=2", "gnm_undirected;n=256;m=1024;seed=3"),
        ::testing::Values(
            HypergraphModel::EDGE, HypergraphModel::NEIGHBORHOOD, HypergraphModel::OPEN_NEIGHBORHOOD,
            HypergraphModel::DUAL)));

TEST(GraphToHypergraph, OptionStringRequiresMatchingKind) {
    KaGen generator(MPI_COMM_WORLD);
    EXPECT_THROW(generator.GenerateFromOptionString("rgg2d;n=64;r=0.1;hypergraph_model=dual"), ConfigurationError);
    EXPECT_THROW(
        generator.GenerateHypergraphFromOptionString("hyper_rgg2d;n=64;r=0.1;hypergraph_model=dual"),
        ConfigurationError);
    EXPECT_THROW(
        generator.GenerateHypergraphFromOptionString(
            "rgg2d;n=64;r=0.1;hypergraph_model=edge;hypergraph_net_weights=degree"),
        ConfigurationError);
}
} // namespace
} // namespace kagen
