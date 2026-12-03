#include "kagen/in_memory_facade.h"

#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/factories.h"
#include "kagen/generators/generator.h"
#include "kagen/io.h"
#include "kagen/tools/statistics.h"
#include "kagen/tools/validator.h"

#include <mpi.h>
#ifdef KAGEN_ENABLE_PEAK_RSS
    #include <sys/resource.h>
#endif

#include <cmath>
#include <iomanip>
#include <iostream>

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

void GenerateInMemoryToDisk(PGeneratorConfig config, MPI_Comm comm) {
    PEID size, rank;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);

    const auto io_comm = config.generator == GeneratorType::FILE ? std::optional{comm} : std::nullopt;
    WithCollectiveIO(io_comm, [&] { ValidateIOConfiguration(config, rank, size); });

    const GraphRepresentation representation =
        config.is_hypergraph ? GraphRepresentation::CSR : GraphRepresentation::EDGE_LIST;

    auto instance = GenerateInMemory(config, representation, comm);

    const auto t_start_io = MPI_Wtime();

    const std::string base_filename = config.output_graph.filename;
    for (const FileFormat& format: config.output_graph.formats) {
        const auto& factory = GetGraphFormatFactory(format);

        const std::string filename   = (config.output_graph.extension && !factory->DefaultExtensions().empty())
                                           ? base_filename + "." + factory->DefaultExtensions().front()
                                           : base_filename;
        config.output_graph.filename = filename;

        const auto info = std::visit([&](const auto& result) { return GraphInfo(result, comm); }, instance);
        auto writer = factory->CreateWriterForInstance(config.output_graph, instance, info, rank, size);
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

GeneratedInstance GenerateInMemory(
    const PGeneratorConfig& config_template, GraphRepresentation representation, MPI_Comm comm,
    const std::optional<InstanceKind> expected_kind) {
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

    auto generator = factory->CreateCollectively(config, rank, size, comm);
    const bool is_hypergraph = generator->IsHypergraph();
    const auto kind = is_hypergraph ? InstanceKind::HYPERGRAPH : InstanceKind::GRAPH;
    if (expected_kind && *expected_kind != kind) {
        throw ConfigurationError(
            is_hypergraph ? "options request a hypergraph; expected a graph"
                          : "options request a graph; expected a hypergraph");
    }
    if (is_hypergraph) {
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

    auto instance = generator->TakeInstance();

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
            std::cout << "Validating " << (is_hypergraph ? "hypergraph" : "graph") << " ... " << std::flush;
        }

        // Distinct geometric centers may legitimately induce identical pin sets.
        const bool allow_multi_edges = config.allow_duplicates || config.generator == GeneratorType::HRGG_2D
                                       || config.generator == GeneratorType::H_RHG;
        bool success = is_hypergraph ? ValidateHypergraph(std::get<Hypergraph>(instance), allow_multi_edges, comm)
                                     : ValidateGraph(std::get<Graph>(instance), config.self_loops, config.directed, false, comm);
        MPI_Allreduce(MPI_IN_PLACE, &success, 1, MPI_C_BOOL, MPI_LAND, comm);
        if (!success) {
            if (output_error) {
                std::cerr << "Error: " << (is_hypergraph ? "hypergraph" : "graph") << " validation failed\n";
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

        if (is_hypergraph) {
            const auto& hypergraph = std::get<Hypergraph>(instance);
            if (config.statistics_level >= StatisticsLevel::BASIC) {
                PrintBasicHypergraphStatistics(hypergraph, rank == ROOT, comm);
            }
            if (config.statistics_level >= StatisticsLevel::ADVANCED) {
                PrintAdvancedHypergraphStatistics(hypergraph, rank == ROOT, comm);
            }
        } else if (representation == GraphRepresentation::EDGE_LIST) {
            auto& graph = std::get<Graph>(instance);
            if (config.statistics_level >= StatisticsLevel::BASIC) {
                PrintBasicStatistics(graph.edges, graph.vertex_range, rank == ROOT, comm);
            }
            if (config.statistics_level >= StatisticsLevel::ADVANCED) {
                PrintAdvancedStatistics(graph.edges, graph.vertex_range, rank == ROOT, comm);
            }
        } else { // CSR
            auto& graph = std::get<Graph>(instance);
            if (config.statistics_level >= StatisticsLevel::BASIC) {
                PrintBasicStatistics(graph.xadj, graph.adjncy, graph.vertex_range, rank == ROOT, comm);
            }
            if (config.statistics_level >= StatisticsLevel::ADVANCED) {
                PrintAdvancedStatistics(graph.xadj, graph.adjncy, graph.vertex_range, rank == ROOT, comm);
            }
        }
        if (output_info && config.statistics_level != StatisticsLevel::NONE) {
            std::cout << "-------------------------------------------------------------------------------" << '\n';
        }
    }

    return instance;
}
} // namespace kagen
