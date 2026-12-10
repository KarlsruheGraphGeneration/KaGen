#include "kagen/io.h"

#include "kagen/context.h"
#include "kagen/io/coordinates.h"
#include "kagen/io/dot.h"
#include "kagen/io/edgelist.h"
#include "kagen/io/freight-netl.h"
#include "kagen/io/hmetis.h"
#include "kagen/io/metis.h"
#include "kagen/io/netd_are.h"
#include "kagen/io/parhip.h"
#include "kagen/io/zoltan.h"
#include "kagen/kagen.h"
#include "kagen/tools/postprocessor.h"
#include "kagen/tools/utils.h"

#include <mpi.h>

#include <memory>
#include <sstream>

namespace kagen {
const std::unordered_map<FileFormat, std::unique_ptr<FileFormatFactory>>& GetGraphFormatFactories() {
    static std::unordered_map<FileFormat, std::unique_ptr<FileFormatFactory>> factories;
    if (factories.empty()) {
        factories[FileFormat::NOOP]                        = std::make_unique<NoopFactory>();
        factories[FileFormat::EDGE_LIST]                   = std::make_unique<EdgelistFactory>();
        factories[FileFormat::EDGE_LIST_UNDIRECTED]        = std::make_unique<UndirectedEdgelistFactory>();
        factories[FileFormat::BINARY_EDGE_LIST]            = std::make_unique<BinaryEdgelistFactory>();
        factories[FileFormat::BINARY_EDGE_LIST_UNDIRECTED] = std::make_unique<UndirectedBinaryEdgelistFactory>();
        factories[FileFormat::PLAIN_EDGE_LIST]             = std::make_unique<PlainEdgelistFactory>();
        factories[FileFormat::XTRAPULP]                    = std::make_unique<XtrapulpFactory>();
        factories[FileFormat::METIS]                       = std::make_unique<MetisFactory>();
        factories[FileFormat::HMETIS]                      = std::make_unique<HmetisFactory>();
        factories[FileFormat::ZOLTAN]                      = std::make_unique<ZoltanFactory>();
        factories[FileFormat::HMETIS_DIRECTED]             = std::make_unique<DirectedHmetisFactory>();
        factories[FileFormat::DOT]                         = std::make_unique<DotFactory>();
        factories[FileFormat::DOT_DIRECTED]                = std::make_unique<DirectedDotFactory>();
        factories[FileFormat::COORDINATES]                 = std::make_unique<CoordinatesFactory>();
        factories[FileFormat::PARHIP]                      = std::make_unique<ParhipFactory>();

        // Experimental formats
        factories[FileFormat::FREIGHT_NETL_EP]           = std::make_unique<FreightNetlEpFactory>();
        factories[FileFormat::FREIGHT_NETL]              = std::make_unique<FreightNetlFactory>();
        factories[FileFormat::HMETIS_EP]                 = std::make_unique<HmetisEpFactory>();
        factories[FileFormat::WEIGHTED_BINARY_EDGE_LIST] = std::make_unique<WeightedBinaryEdgelistFactory>();
        factories[FileFormat::NETD_ARE]                  = std::make_unique<NetDAreFactory>();
    }
    return factories;
}

const std::unique_ptr<FileFormatFactory>& GetGraphFormatFactory(const FileFormat format) {
    const auto& factories = GetGraphFormatFactories();
    const auto  it        = factories.find(format);
    if (it != factories.end()) {
        return (*it).second;
    }

    std::stringstream error_msg;
    error_msg << "there is no file format with name " << format;
    throw IOError(error_msg.str());
}

namespace {
std::string GetExtension(const std::string& filename) {
    const auto last_dot_pos = filename.find_last_of('.');
    if (last_dot_pos != std::string::npos) {
        return filename.substr(last_dot_pos + 1);
    }
    return filename;
}
} // namespace

namespace {
const char* TypeName(const GraphType type) {
    return type == GraphType::HYPERGRAPH ? "hypergraphs" : "graphs";
}

bool CanReadAny(const FileFormatFactory& factory) {
    return factory.CanRead(GraphType::GRAPH) || factory.CanRead(GraphType::HYPERGRAPH);
}

const FileFormatFactory& FindInputFactory(const std::string& filename, const std::optional<GraphType> required_type) {
    const std::string extension = GetExtension(filename);
    const auto&       factories = GetGraphFormatFactories();

    // Each file format can register itself under multiple extensions, which are sorted by priority.
    // Thus, after each loop over all formats, increase priority and try again, until there are no more candidates left.
    std::size_t candidates = factories.size();
    for (std::size_t priority = 0; candidates > 0; ++priority) {
        candidates = 0;

        for (const auto& [format, factory]: factories) {
            const auto& extensions = factory->DefaultExtensions();
            if (extensions.size() <= priority) {
                continue;
            }

            ++candidates;

            if (extensions[priority] == extension && CanReadAny(*factory)
                && (!required_type || factory->CanRead(*required_type))) {
                return *factory;
            }
        }
    }

    std::stringstream error_msg;
    error_msg << "no compatible reader for filename " << filename << " with file extension " << extension;
    if (required_type == GraphType::HYPERGRAPH) {
        error_msg << ": hypergraph input is not supported";
    }
    throw IOError(error_msg.str());
}

const FileFormatFactory& FindInputFactory(
    const FileFormat format, const InputGraphConfig& config, const std::optional<GraphType> required_type) {
    if (format == FileFormat::EXTENSION) {
        return FindInputFactory(config.filename, required_type);
    }

    const auto& factories = GetGraphFormatFactories();
    const auto  it        = factories.find(format);
    if (it == factories.end() || !CanReadAny(*it->second)) {
        std::stringstream error_msg;
        error_msg << "file format " << format << " not available for reading";
        throw IOError(error_msg.str());
    }
    if (required_type && !it->second->CanRead(*required_type)) {
        std::stringstream error;
        error << "input format " << format << " does not support reading " << TypeName(*required_type);
        throw IOError(error.str());
    }
    return *it->second;
}
} // namespace

std::unique_ptr<GraphReader>
CreateGraphReader(const std::string& filename, const InputGraphConfig& config, const PEID rank, const PEID size) {
    return FindInputFactory(filename, GraphType::GRAPH).CreateReader(config, rank, size);
}

std::unique_ptr<GraphReader>
CreateGraphReader(const FileFormat format, const InputGraphConfig& config, const PEID rank, const PEID size) {
    return FindInputFactory(format, config, GraphType::GRAPH).CreateReader(config, rank, size);
}

std::unique_ptr<HypergraphReader>
CreateHypergraphReader(const std::string& filename, const InputGraphConfig& config, const PEID rank, const PEID size) {
    return FindInputFactory(filename, GraphType::HYPERGRAPH).CreateHypergraphReader(config, rank, size);
}

std::unique_ptr<HypergraphReader>
CreateHypergraphReader(const FileFormat format, const InputGraphConfig& config, const PEID rank, const PEID size) {
    return FindInputFactory(format, config, GraphType::HYPERGRAPH).CreateHypergraphReader(config, rank, size);
}

GraphType ResolveInputType(const InputGraphConfig& config, const std::optional<GraphType> required_type) {
    const auto& factory = FindInputFactory(config.format, config, required_type);
    if (required_type) {
        return *required_type;
    }
    return factory.CanRead(GraphType::GRAPH) ? GraphType::GRAPH : GraphType::HYPERGRAPH;
}

bool ProbeInput(const InputGraphConfig& config, const bool require_hypergraph, const PEID rank, const PEID size) {
    const auto required = require_hypergraph ? std::optional{GraphType::HYPERGRAPH} : std::nullopt;
    if (ResolveInputType(config, required) == GraphType::HYPERGRAPH) {
        CreateHypergraphReader(config.format, config, rank, size);
        return true;
    }
    CreateGraphReader(config.format, config, rank, size);
    return false;
}

void ValidateOutputFormats(const OutputGraphConfig& config, const GraphType type) {
    for (const auto format: config.formats) {
        if (!GetGraphFormatFactory(format)->CanWrite(type)) {
            if (format == FileFormat::HMETIS_DIRECTED && type == GraphType::HYPERGRAPH) {
                throw IOError("hmetis-directed does not support hypergraphs; use hmetis instead");
            }
            std::stringstream error;
            error << "output format " << format << " does not support writing " << TypeName(type);
            if (type == GraphType::HYPERGRAPH) {
                error << "; choose hmetis or zoltan (or coordinates/noop)";
            }
            throw IOError(error.str());
        }
        if (format == FileFormat::ZOLTAN) {
            ZoltanWriter::ValidateOutputConfig(config);
        }
    }
}

void ValidateIOConfiguration(PGeneratorConfig& config, const PEID rank, const PEID size) {
    switch (config.generator) {
        case GeneratorType::H_GNM:
        case GeneratorType::H_GNP:
        case GeneratorType::HRGG_2D:
        case GeneratorType::H_RHG:
        case GeneratorType::CIGAM:
            config.is_hypergraph = true;
            break;
        case GeneratorType::FILE:
            config.is_hypergraph = ProbeInput(config.input_graph, config.is_hypergraph, rank, size);
            break;
        default:
            if (config.is_hypergraph)
                throw IOError("selected graph generator does not produce hypergraphs");
    }
    if (config.is_hypergraph && config.hypergraph_model != HypergraphModel::NONE) {
        throw IOError("hypergraph models can only be built from graphs");
    }
    const bool writes_hypergraph = config.is_hypergraph || config.hypergraph_model != HypergraphModel::NONE;
    ValidateOutputFormats(config.output_graph, writes_hypergraph ? GraphType::HYPERGRAPH : GraphType::GRAPH);
}

std::vector<SInt> ReadExplicitVertexDistribution(const std::string& filename, const bool is_prefix_sum) {
    MappedFileToker toker(filename);
    toker.SkipSpaces();

    std::vector<SInt> number_of_vertices;
    while (toker.ValidPosition()) {
        toker.SkipSpaces();
        number_of_vertices.push_back(toker.ScanUnsigned());
        toker.SkipLine();
    }

    if (!is_prefix_sum) {
        number_of_vertices.push_back(0);
        std::exclusive_scan(number_of_vertices.begin(), number_of_vertices.end(), number_of_vertices.begin(), SInt{0});
    }

    return number_of_vertices;
}

GraphFragment ReadGraphFragment(
    GraphReader& reader, const GraphRepresentation representation, const InputGraphConfig& config, const PEID rank,
    const PEID size) {
    const auto [n, m] = reader.ReadSize();

    if (reader.HasDeficit(ReaderDeficits::REQUIRES_REDISTRIBUTION)
        && config.distribution == GraphDistribution::BALANCE_EDGES) {
        throw std::invalid_argument("not implemented");
    }

    // If we need postprocessing, always generate an edge list because postprocessing is not implemented for CSR
    GraphRepresentation actual_representation =
        reader.HasDeficit(ReaderDeficits::REQUIRES_REDISTRIBUTION) ? GraphRepresentation::EDGE_LIST : representation;

    SInt from    = 0;
    SInt to_node = std::numeric_limits<SInt>::max();
    SInt to_edge = std::numeric_limits<SInt>::max();

    switch (config.distribution) {
        case GraphDistribution::ROOT: {
            if (rank == 0) {
                from    = 0;
                to_node = n;
            } else {
                from    = n;
                to_node = n;
            }
            break;
        }

        case GraphDistribution::BALANCE_VERTICES: {
            std::tie(from, to_node) = ComputeRange(n, size, rank);
            break;
        }

        case GraphDistribution::BALANCE_EDGES: {
            const auto edge_range = ComputeRange(m, size, rank);
            from                  = reader.FindNodeByEdge(edge_range.first);
            to_edge               = edge_range.second;
            break;
        }

        case GraphDistribution::EXPLICIT: {
            auto distribution = ReadExplicitVertexDistribution(
                config.explicit_distribution_filename, config.explicit_distribution_is_prefix_sum);
            from    = distribution[rank];
            to_node = distribution[rank + 1];
            break;
        }
    }

    return {
        reader.Read(from, to_node, to_edge, actual_representation),
        reader.Deficits(),
    };
}

Graph FinalizeGraphFragment(GraphFragment fragment, const bool output, MPI_Comm comm) {
    if (fragment.deficits & ReaderDeficits::REQUIRES_REDISTRIBUTION) {
        if (fragment.graph.representation == GraphRepresentation::CSR) {
            throw std::invalid_argument("not implemented");
        }

        const PEID size = GetCommSize(comm);
        const PEID rank = GetCommRank(comm);

        if (output) {
            std::cout << "redistributing edges ... " << std::flush;
        }

        const SInt n = [&] {
            SInt n = 0;
            if (fragment.deficits & ReaderDeficits::UNKNOWN_NUM_VERTICES) {
                n = FindNumberOfVerticesInEdgelist(fragment.graph.edges, comm);
            } else {
                n = fragment.graph.vertex_range.second;
                MPI_Bcast(&n, 1, KAGEN_MPI_SINT, size - 1, comm);
            }
            return n;
        }();

        std::tie(fragment.graph.vertex_range.first, fragment.graph.vertex_range.second) = ComputeRange(n, size, rank);
        RedistributeEdgesByVertexRange(fragment.graph.edges, fragment.graph.vertex_range, comm);
    }

    return std::move(fragment.graph);
}

void WriteGraph(GraphWriter& writer, const OutputGraphConfig& config, const bool output, MPI_Comm comm) {
    const PEID size = GetCommSize(comm);
    const PEID rank = GetCommRank(comm);

    const std::string filename = config.distributed ? config.filename + "." + std::to_string(rank) : config.filename;

    // Each rank owns its fragment. Only rank zero creates the shared output file.
    bool opened = true;
    if (config.distributed || rank == 0) {
        const std::ofstream out(filename);
        opened = static_cast<bool>(out);
    }
    MPI_Allreduce(MPI_IN_PLACE, &opened, 1, MPI_C_BOOL, MPI_LAND, comm);
    if (!opened) {
        throw IOError("cannot open output for " + config.filename);
    }

    if (config.distributed) {
        // Distributed output: each PE writes its part of the graph to
        // its own file This allows parallel writes to parallel file
        // systems

        if (output) {
            std::cout << "Writing graph to [" << config.filename << ".0";
            if (size > 2) {
                std::cout << ", ...";
            }
            if (size > 1) {
                std::cout << ", " << config.filename << "." << size - 1;
            }
            std::cout << "] ... " << std::flush;
        }

        bool continue_with_next_pass = true;
        for (int pass = 0; continue_with_next_pass; ++pass) {
            continue_with_next_pass = writer.Write(pass, filename);
        }

        if (output) {
            std::cout << "OK" << std::endl;
        }
    } else {
        // Sequential output (default): all PEs write the the same file,
        // sequentially

        if (output) {
            std::cout << "Writing graph to " << filename << " ..." << std::endl;
        }

        bool continue_with_next_pass = true;
        for (int pass = 0; continue_with_next_pass; ++pass) {
            for (PEID pe = 0; pe < size; ++pe) {
                if (output) {
                    std::cout << "  Writing subgraph of PE " << pe + 1 << " / " << size << " (pass " << pass << ") ... "
                              << std::flush;
                }
                if (rank == pe) {
                    continue_with_next_pass = writer.Write(pass, filename);
                }
                MPI_Barrier(comm);
                if (output) {
                    std::cout << "OK" << std::endl;
                }
            }
        }
    }
}
} // namespace kagen
