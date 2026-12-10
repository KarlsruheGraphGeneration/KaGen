#include "kagen/in_memory_facade.h"

#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/factories.h"
#include "kagen/generators/generator.h"
#include "kagen/io.h"
#include "kagen/tools/graph_to_hypergraph.h"
#include "kagen/tools/statistics.h"
#include "kagen/tools/validator.h"

#include <mpi.h>
#ifdef KAGEN_ENABLE_PEAK_RSS
    #include <sys/resource.h>
#endif

#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <type_traits>
#include <variant>

namespace kagen {
#ifdef KAGEN_ENABLE_PEAK_RSS
namespace {
long PeakRSSKiB() {
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    #ifdef __APPLE__
    return usage.ru_maxrss / 1024; // bytes on macOS
    #else
    return usage.ru_maxrss; // KiB on Linux
    #endif
}
} // namespace
#endif

namespace {
template <typename Instance>
constexpr bool kIsHypergraph = std::is_same_v<Instance, Hypergraph>;

template <typename Instance>
constexpr const char* kInstanceName = kIsHypergraph<Instance> ? "hypergraph" : "graph";

//! Returns the configuration with parameters normalized by the generator factory.
PGeneratorConfig NormalizeConfig(const PGeneratorConfig& config_template, MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const bool output_error = rank == ROOT;
    const bool output_info  = rank == ROOT && !config_template.quiet;

    if (output_info && config_template.print_header) {
        PrintHeader(config_template);
    }

    auto             factory = CreateGeneratorFactory(config_template.generator);
    PGeneratorConfig config;
    try {
        const auto io_comm = config_template.generator == GeneratorType::FILE ? std::optional{comm} : std::nullopt;
        WithCollectiveIO(io_comm, [&] {
            config = factory->NormalizeParameters(config_template, rank, size, output_info);
        });
    } catch (const kagen::ConfigurationError& ex) {
        if (output_error) {
            std::cerr << "Error: " << ex.what() << "\n";
        }
        MPI_Barrier(comm);
        MPI_Abort(comm, 1);
    }
    return config;
}

//! Generators keep a reference to `config`: it must outlive the returned generator.
std::unique_ptr<Generator> CreateGenerator(const PGeneratorConfig& config, MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    return CreateGeneratorFactory(config.generator)->CreateCollectively(config, rank, size, comm);
}

bool Validate(Graph& graph, const PGeneratorConfig& config, MPI_Comm comm) {
    return ValidateGraph(graph, config.self_loops, config.directed, false, comm);
}

bool Validate(const Hypergraph& hypergraph, const PGeneratorConfig& config, MPI_Comm comm) {
    // Distinct geometric centers may legitimately induce identical pin sets.
    // Vertices with equal neighborhoods (or leaves of the same edge) induce equal nets in the graph models.
    const bool allow_multi_edges = config.allow_duplicates || config.generator == GeneratorType::HRGG_2D
                                   || config.generator == GeneratorType::H_RHG
                                   || (config.hypergraph_model != HypergraphModel::NONE
                                       && config.hypergraph_model != HypergraphModel::EDGE);
    return ValidateHypergraph(hypergraph, allow_multi_edges, comm);
}

void PrintStatistics(
    Graph& graph, const GraphRepresentation representation, const StatisticsLevel level, const bool root,
    MPI_Comm comm) {
    if (representation == GraphRepresentation::EDGE_LIST) {
        if (level >= StatisticsLevel::BASIC) {
            PrintBasicStatistics(graph.edges, graph.vertex_range, root, comm);
        }
        if (level >= StatisticsLevel::ADVANCED) {
            PrintAdvancedStatistics(graph.edges, graph.vertex_range, root, comm);
        }
    } else { // CSR
        if (level >= StatisticsLevel::BASIC) {
            PrintBasicStatistics(graph.xadj, graph.adjncy, graph.vertex_range, root, comm);
        }
        if (level >= StatisticsLevel::ADVANCED) {
            PrintAdvancedStatistics(graph.xadj, graph.adjncy, graph.vertex_range, root, comm);
        }
    }
}

void PrintStatistics(
    const Hypergraph& hypergraph, GraphRepresentation, const StatisticsLevel level, const bool root, MPI_Comm comm) {
    if (level >= StatisticsLevel::BASIC) {
        PrintBasicHypergraphStatistics(hypergraph, root, comm);
    }
    if (level >= StatisticsLevel::ADVANCED) {
        PrintAdvancedHypergraphStatistics(hypergraph, root, comm);
    }
}

std::unique_ptr<GraphWriter> CreateWriter(
    const FileFormatFactory& factory, const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank,
    PEID size) {
    return factory.CreateWriter(config, graph, info, rank, size);
}

std::unique_ptr<GraphWriter> CreateWriter(
    const FileFormatFactory& factory, const OutputGraphConfig& config, Hypergraph& hypergraph, GraphInfo info,
    PEID rank, PEID size) {
    return factory.CreateHypergraphWriter(config, hypergraph, info, rank, size);
}

//! Runs the generation pipeline that graphs and hypergraphs share; only taking the result, validation and statistics
//! depend on the instance type. The caller must have checked that the generator produces `Instance`.
template <typename Instance>
Instance RunGenerator(
    const PGeneratorConfig& config, std::unique_ptr<Generator> generator, GraphRepresentation representation,
    MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const bool output_error = rank == ROOT;
    const bool output_info  = rank == ROOT && !config.quiet;

    if constexpr (kIsHypergraph<Instance>) {
        if (config.permute) {
            throw ConfigurationError("Vertex permutation is not implemented for hypergraphs yet");
        }
        if (config.edge_weights.generator_type == EdgeWeightGeneratorType::EUCLIDEAN_DISTANCE) {
            throw ConfigurationError("euclidean distance edge weights are not supported for hypergraphs");
        }
        representation = GraphRepresentation::CSR;
    }

    if (output_info) {
        std::cout << "Generating graph ... " << std::flush;
    }

    const auto t_start_graphgen = MPI_Wtime();

    generator->Generate(representation);
    MPI_Barrier(comm);

    if (output_info) {
        std::cout << "OK" << std::endl;
    }

    const SInt num_edges_before_finalize = generator->GetNumberOfEdges();
    if (output_info) {
        std::cout << "Finalizing graph ... " << std::flush;
    }
    if (!config.skip_postprocessing) {
        generator->Finalize(comm);
        MPI_Barrier(comm);
    }
    if (output_info) {
        std::cout << "OK" << std::endl;
    }
    const SInt num_edges_after_finalize = generator->GetNumberOfEdges();

    if (output_info) {
        std::cout << "Generating weights ... " << std::flush;
    }
    generator->GenerateEdgeWeights(config.edge_weights, comm);
    generator->GenerateVertexWeights(config.vertex_weights, comm);
    if (output_info) {
        std::cout << "OK" << std::endl;
    }

    const auto t_end_graphgen = MPI_Wtime();

    if (!config.skip_postprocessing && !config.quiet) {
        SInt num_global_edges_before, num_global_edges_after;
        MPI_Reduce(&num_edges_before_finalize, &num_global_edges_before, 1, KAGEN_MPI_SINT, MPI_SUM, ROOT, comm);
        MPI_Reduce(&num_edges_after_finalize, &num_global_edges_after, 1, KAGEN_MPI_SINT, MPI_SUM, ROOT, comm);

        if (num_global_edges_before != num_global_edges_after && output_info) {
            std::cout << "The number of edges changed from " << num_global_edges_before << " to "
                      << num_global_edges_after << " during finalization (= by "
                      << std::abs(
                             static_cast<SSInt>(num_global_edges_after) - static_cast<SSInt>(num_global_edges_before))
                      << ")" << std::endl;
        }
    }
    if (config.permute) {
        generator->PermuteVertices(config, comm);
    }

    Instance instance = std::get<Instance>(generator->TakeInstance());

#ifdef KAGEN_ENABLE_PEAK_RSS
    long max_peak_rss_kib = 0;
    long sum_peak_rss_kib = 0;

    const long local_peak_rss_kib = PeakRSSKiB();
    MPI_Reduce(&local_peak_rss_kib, &max_peak_rss_kib, 1, MPI_LONG, MPI_MAX, ROOT, comm);
    MPI_Reduce(&local_peak_rss_kib, &sum_peak_rss_kib, 1, MPI_LONG, MPI_SUM, ROOT, comm);
#endif

    // Validation
    if (config.validate_simple_graph) {
        if (output_info) {
            std::cout << "Validating " << kInstanceName<Instance> << " ... " << std::flush;
        }

        bool success = Validate(instance, config, comm);
        MPI_Allreduce(MPI_IN_PLACE, &success, 1, MPI_C_BOOL, MPI_LAND, comm);
        if (!success) {
            if (output_error) {
                std::cerr << "Error: " << kInstanceName<Instance> << " validation failed\n";
            }
            MPI_Abort(comm, 1);
        } else if (output_info) {
            std::cout << "OK" << '\n';
        }
    }

    // Statistics
    if (!config.quiet) {
        if (output_info) {
            std::cout << "Generation took " << std::fixed << std::setprecision(3) << t_end_graphgen - t_start_graphgen
                      << " seconds" << '\n';
#ifdef KAGEN_ENABLE_PEAK_RSS
            std::cout << "Peak RSS max: " << max_peak_rss_kib << " KiB" << '\n';
            std::cout << "Peak RSS avg: " << (sum_peak_rss_kib / size) << " KiB" << '\n';
#endif

            std::cout << "-------------------------------------------------------------------------------" << '\n';
        }

        PrintStatistics(instance, representation, config.statistics_level, rank == ROOT, comm);

        if (output_info && config.statistics_level != StatisticsLevel::NONE) {
            std::cout << "-------------------------------------------------------------------------------" << '\n';
        }
    }

    return instance;
}

template <typename Instance>
void WriteToDisk(Instance& instance, PGeneratorConfig config, MPI_Comm comm) {
    PEID size, rank;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);

    const auto t_start_io = MPI_Wtime();

    const std::string base_filename = config.output_graph.filename;
    for (const FileFormat& format: config.output_graph.formats) {
        const auto& factory = GetGraphFormatFactory(format);

        const std::string filename   = (config.output_graph.extension && !factory->DefaultExtensions().empty())
                                           ? base_filename + "." + factory->DefaultExtensions().front()
                                           : base_filename;
        config.output_graph.filename = filename;

        const auto info   = GraphInfo(instance, comm);
        auto       writer = CreateWriter(*factory, config.output_graph, instance, info, rank, size);
        if (writer != nullptr) {
            WriteGraph(*writer.get(), config.output_graph, rank == ROOT && !config.quiet, comm);
        }
    }

    const auto t_end_io = MPI_Wtime();

    if (!config.quiet && rank == ROOT) {
        std::cout << "IO took " << std::fixed << std::setprecision(3) << t_end_io - t_start_io << " seconds"
                  << std::endl;
    }
}

void ValidateHypergraphModel(const PGeneratorConfig& config, const bool is_hypergraph) {
    if (config.hypergraph_model == HypergraphModel::NONE) {
        return;
    }
    if (is_hypergraph) {
        throw ConfigurationError("hypergraph models can only be built from graphs");
    }
    if (config.directed
        && (config.hypergraph_model == HypergraphModel::EDGE || config.hypergraph_model == HypergraphModel::DUAL)) {
        throw ConfigurationError("the edge and dual hypergraph models require an undirected graph");
    }
    if (config.hypergraph_model == HypergraphModel::EDGE
        && config.hypergraph_net_weights == HypergraphNetWeights::DEGREE) {
        throw ConfigurationError("degree net weights are not available for the edge hypergraph model");
    }
}

//! Generates a graph and transforms it into the configured hypergraph model. Generators build edge lists, thus the
//! graph is always generated as edge list.
Hypergraph RunGeneratorAndBuildHypergraphModel(
    const PGeneratorConfig& config, std::unique_ptr<Generator> generator, MPI_Comm comm) {
    PEID rank;
    MPI_Comm_rank(comm, &rank);
    const bool output_info = rank == ROOT && !config.quiet;

    Graph graph = RunGenerator<Graph>(config, std::move(generator), GraphRepresentation::EDGE_LIST, comm);

    if (output_info) {
        std::cout << "Building " << config.hypergraph_model << " hypergraph model ... " << std::flush;
    }
    const auto t_start    = MPI_Wtime();
    Hypergraph hypergraph = TransformGraphToHypergraph(
        std::move(graph), config.hypergraph_model, config.hypergraph_net_weights, static_cast<SInt>(config.seed), comm);
    MPI_Barrier(comm);
    const auto t_end = MPI_Wtime();
    if (output_info) {
        std::cout << "OK" << '\n';
    }

    if (config.validate_simple_graph) {
        if (output_info) {
            std::cout << "Validating hypergraph ... " << std::flush;
        }
        bool success = Validate(hypergraph, config, comm);
        MPI_Allreduce(MPI_IN_PLACE, &success, 1, MPI_C_BOOL, MPI_LAND, comm);
        if (!success) {
            if (rank == ROOT) {
                std::cerr << "Error: hypergraph validation failed\n";
            }
            MPI_Abort(comm, 1);
        } else if (output_info) {
            std::cout << "OK" << '\n';
        }
    }

    if (!config.quiet) {
        if (output_info) {
            std::cout << "Building the hypergraph model took " << std::fixed << std::setprecision(3)
                      << t_end - t_start << " seconds" << '\n';
            std::cout << "-------------------------------------------------------------------------------" << '\n';
        }
        PrintStatistics(hypergraph, GraphRepresentation::CSR, config.statistics_level, rank == ROOT, comm);
        if (output_info && config.statistics_level != StatisticsLevel::NONE) {
            std::cout << "-------------------------------------------------------------------------------" << '\n';
        }
    }

    return hypergraph;
}
} // namespace

void GenerateInMemoryToDisk(PGeneratorConfig config, MPI_Comm comm) {
    PEID size, rank;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);

    const auto io_comm = config.generator == GeneratorType::FILE ? std::optional{comm} : std::nullopt;
    WithCollectiveIO(io_comm, [&] { ValidateIOConfiguration(config, rank, size); });

    // The generator decides the instance kind, e.g., after probing an input file.
    const PGeneratorConfig normalized_config = NormalizeConfig(config, comm);
    auto                   generator         = CreateGenerator(normalized_config, comm);
    ValidateHypergraphModel(normalized_config, generator->IsHypergraph());
    if (normalized_config.hypergraph_model != HypergraphModel::NONE) {
        auto hypergraph = RunGeneratorAndBuildHypergraphModel(normalized_config, std::move(generator), comm);
        WriteToDisk(hypergraph, std::move(config), comm);
    } else if (generator->IsHypergraph()) {
        auto hypergraph =
            RunGenerator<Hypergraph>(normalized_config, std::move(generator), GraphRepresentation::CSR, comm);
        WriteToDisk(hypergraph, std::move(config), comm);
    } else {
        auto graph = RunGenerator<Graph>(normalized_config, std::move(generator), GraphRepresentation::EDGE_LIST, comm);
        WriteToDisk(graph, std::move(config), comm);
    }
}

template <typename Instance>
Instance GenerateInMemory(const PGeneratorConfig& config, const GraphRepresentation representation, MPI_Comm comm) {
    const PGeneratorConfig normalized_config = NormalizeConfig(config, comm);
    auto                   generator         = CreateGenerator(normalized_config, comm);
    ValidateHypergraphModel(normalized_config, generator->IsHypergraph());
    if (normalized_config.hypergraph_model != HypergraphModel::NONE) {
        if constexpr (kIsHypergraph<Instance>) {
            // The graph representation is fixed by the transformation
            return RunGeneratorAndBuildHypergraphModel(normalized_config, std::move(generator), comm);
        } else {
            throw ConfigurationError("options request a hypergraph model; expected a graph");
        }
    }
    if (generator->IsHypergraph() != kIsHypergraph<Instance>) {
        throw ConfigurationError(
            kIsHypergraph<Instance> ? "options request a graph; expected a hypergraph"
                                    : "options request a hypergraph; expected a graph");
    }
    return RunGenerator<Instance>(normalized_config, std::move(generator), representation, comm);
}

template Graph      GenerateInMemory<Graph>(const PGeneratorConfig&, GraphRepresentation, MPI_Comm);
template Hypergraph GenerateInMemory<Hypergraph>(const PGeneratorConfig&, GraphRepresentation, MPI_Comm);
} // namespace kagen
