#include "kagen/tools/graph_to_hypergraph.h"

#include "kagen/generators/generator.h"
#include "kagen/kagen.h"
#include "kagen/tools/validator.h"

#include "gather.h"
#include "hypergraph/utils.h"

#include <gtest/gtest.h>
#include <mpi.h>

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
    graph.vertex_range   = LocalVertexRange(kNumVertices);
    graph.representation = representation;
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
            BuildLocalGraph(representation, weighted), model, net_weights, MPI_COMM_WORLD);

        EXPECT_EQ(GlobalNumberOfVertices(hypergraph), expected.num_vertices);
        EXPECT_EQ(GatherHypergraph(hypergraph), expected.nets);
        EXPECT_EQ(AllgatherWeights(hypergraph.hyperedge_weights), expected.net_weights);
        EXPECT_EQ(AllgatherWeights(hypergraph.vertex_weights), expected.vertex_weights);
        EXPECT_TRUE(ValidateHypergraph(hypergraph, true, MPI_COMM_WORLD));
    }
}

TEST(GraphToHypergraph, EdgeModel) {
    ExpectTransformation(
        HypergraphModel::EDGE, HypergraphNetWeights::DEFAULT, true,
        {6, {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {3, 4}}, {2, 3, 13, 24, 35}, {100, 101, 102, 103, 104, 105}});
}

TEST(GraphToHypergraph, EdgeModelWithUnitNetWeights) {
    ExpectTransformation(
        HypergraphModel::EDGE, HypergraphNetWeights::UNIT, true,
        {6, {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {3, 4}}, {}, {100, 101, 102, 103, 104, 105}});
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

// Hypervertices (edges): 0 = {0, 1}, 1 = {0, 2}, 2 = {1, 2}, 3 = {2, 3}, 4 = {3, 4}
TEST(GraphToHypergraph, DualModel) {
    ExpectTransformation(
        HypergraphModel::DUAL, HypergraphNetWeights::DEFAULT, true,
        {5, {{0, 1}, {0, 2}, {1, 2, 3}, {3, 4}, {4}}, {100, 101, 102, 103, 104}, {2, 3, 13, 24, 35}});
}

TEST(GraphToHypergraph, DualModelWithDegreeNetWeights) {
    ExpectTransformation(
        HypergraphModel::DUAL, HypergraphNetWeights::DEGREE, false,
        {5, {{0, 1}, {0, 2}, {1, 2, 3}, {3, 4}, {4}}, {2, 2, 3, 2, 1}, {}});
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
        TransformGraphToHypergraph(std::move(graph), HypergraphModel::DUAL, HypergraphNetWeights::DEFAULT, MPI_COMM_WORLD),
        std::runtime_error);
}

//
// Generated graphs: compare against a reference built from the gathered graph.
//
ExpandedHypergraph ReferenceModel(const Graph& local_graph, const HypergraphModel model) {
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
            for (const auto& [u, v]: edges) {
                if (u < v) {
                    nets.push_back({u, v});
                }
            }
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

        case HypergraphModel::DUAL: {
            std::vector<std::pair<SInt, SInt>> ids; // sorted (u, v) with u < v
            for (const auto& [u, v]: edges) {
                if (u < v) {
                    ids.emplace_back(u, v);
                }
            }
            for (SInt v = 0; v < n; ++v) {
                std::vector<SInt> net;
                for (const SInt u: adjacency[v]) {
                    const auto edge = std::make_pair(std::min(u, v), std::max(u, v));
                    net.push_back(std::lower_bound(ids.begin(), ids.end(), edge) - ids.begin());
                }
                std::sort(net.begin(), net.end());
                if (!net.empty()) {
                    nets.push_back(std::move(net));
                }
            }
            break;
        }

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

    std::stringstream model_options;
    model_options << options << ";hypergraph_model=" << model;
    const auto hypergraph = generator.GenerateHypergraphFromOptionString(model_options.str());

    EXPECT_EQ(GatherHypergraph(hypergraph), ReferenceModel(graph, model));
    EXPECT_TRUE(ValidateHypergraph(hypergraph, true, MPI_COMM_WORLD));
}

INSTANTIATE_TEST_SUITE_P(
    GraphToHypergraph, GeneratedGraphToHypergraph,
    ::testing::Combine(
        ::testing::Values("rgg2d;n=512;r=0.05", "rhg;n=512;d=8;gamma=2.8", "gnm_undirected;n=256;m=1024"),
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
