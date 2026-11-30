#include "kagen/external_memory_facade.h"

#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/factories.h"
#include "kagen/io.h"
#include "kagen/io/hmetis.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <string>

namespace kagen {
namespace {
void AddReverseEdges(Edgelist& edges) {
    for (auto& [from, to]: edges) {
        if (from > to) {
            std::swap(from, to);
        }
    }

    std::sort(edges.begin(), edges.end());
    auto it = std::unique(edges.begin(), edges.end());
    edges.erase(it, edges.end());

    edges.reserve(2 * edges.size());

    const std::size_t old_size = edges.size();
    for (std::size_t i = 0; i < old_size; ++i) {
        const auto& [from, to] = edges[i];
        if (from != to) {
            edges.emplace_back(to, from);
        }
    }
}

void AddNonlocalReverseEdges(Edgelist& edges, const std::pair<SInt, SInt>& local_vertices) {
    Edgelist additional_edges;

    for (const auto& [from, to]: edges) {
        if (to < local_vertices.first || to >= local_vertices.second) {
            additional_edges.emplace_back(to, from);
        }
    }

    edges.insert(edges.end(), additional_edges.begin(), additional_edges.end());
}

std::string BufferFilename(const PEID pe, const PGeneratorConfig& config, const bool index) {
    return config.external.tmp_directory + "/KaGen.pe" + std::to_string(pe) + "." + (index ? "index" : "edges");
}

std::string AggregatedBufferFilename(const PEID pe, const PGeneratorConfig& config) {
    return config.external.tmp_directory + "/KaGen.chunk" + std::to_string(pe) + ".aggregated";
}

std::string HypergraphChunkFilename(const PEID chunk, const PGeneratorConfig& config) {
    return config.external.tmp_directory + "/KaGen.chunk" + std::to_string(chunk) + ".hypergraph";
}

SInt SwapoutGraphChunk(
    std::ofstream& out_index, std::ofstream& out_edges, const SInt offset, const Edgelist& edges,
    const std::vector<SInt>& distribution, const PGeneratorConfig& config) {
    std::vector<SInt> index(config.external.num_chunks + 1);

    PEID cur = 0;
    for (const auto& [from, to]: edges) {
        while (cur + 1 < config.external.num_chunks && from >= distribution[cur + 1]) {
            ++cur;
        }
        ++index[cur + 1];
    }

    index.front() = offset;
    std::partial_sum(index.begin(), index.end(), index.begin());

    const std::size_t edge_size = sizeof(typename Edgelist::value_type);
    out_index.write(reinterpret_cast<const char*>(index.data()), sizeof(SInt) * index.size());
    out_edges.write(reinterpret_cast<const char*>(edges.data()), edge_size * edges.size());

    return offset + edges.size();
}

void SwapinEdges(std::ifstream& in, Edgelist& append, const std::pair<SInt, SInt>& range) {
    auto [first_edge, first_invalid_edge] = range;

    const SInt num_edges = first_invalid_edge - first_edge;

    if (num_edges > 0) {
        constexpr std::size_t edge_size = sizeof(typename Edgelist::value_type);

        const std::size_t old_size = append.size();
        append.resize(old_size + num_edges);

        in.seekg(first_edge * edge_size);
        in.read(reinterpret_cast<char*>(append.data() + old_size), edge_size * num_edges);
    }
}

void SwapoutAggregatedGraphChunk(std::ofstream& out, const Graph& graph) {
    const SInt num_edges = graph.edges.size();
    out.write(reinterpret_cast<const char*>(&num_edges), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(graph.edges.data()), sizeof(typename Edgelist::value_type) * num_edges);
}

Edgelist SwapinAggregatedEdgelist(std::ifstream& in) {
    SInt num_edges;
    in.read(reinterpret_cast<char*>(&num_edges), sizeof(SInt));

    Edgelist edges(num_edges);
    in.read(reinterpret_cast<char*>(edges.data()), sizeof(typename Edgelist::value_type) * num_edges);
    return edges;
}

void SwapoutHypergraphChunk(std::ofstream& out, const Hypergraph& graph) {
    HyperedgeOffsets      hyperedge_offsets       = graph.hyperedge_offsets;
    HyperedgeRangeOffsets hyperedge_range_offsets = graph.hyperedge_range_offsets;

    const auto offset_count =
        std::max<std::size_t>(1, std::max(hyperedge_offsets.size(), hyperedge_range_offsets.size()));
    if (hyperedge_offsets.empty())
        hyperedge_offsets.resize(offset_count, 0);
    if (hyperedge_range_offsets.empty())
        hyperedge_range_offsets.resize(offset_count, 0);

    const SInt vertex_range_begin = graph.vertex_range.first;
    const SInt vertex_range_end   = graph.vertex_range.second;

    const SInt num_offsets = static_cast<SInt>(hyperedge_offsets.size());
    const SInt num_pins    = static_cast<SInt>(graph.hyperedge_pins.size());

    const SInt num_range_offsets = static_cast<SInt>(hyperedge_range_offsets.size());
    const SInt num_ranges        = static_cast<SInt>(graph.hyperedge_ranges.size());

    out.write(reinterpret_cast<const char*>(&vertex_range_begin), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(&vertex_range_end), sizeof(SInt));

    out.write(reinterpret_cast<const char*>(&num_offsets), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(hyperedge_offsets.data()), sizeof(SInt) * num_offsets);

    out.write(reinterpret_cast<const char*>(&num_pins), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(graph.hyperedge_pins.data()), sizeof(SInt) * num_pins);

    out.write(reinterpret_cast<const char*>(&num_range_offsets), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(hyperedge_range_offsets.data()), sizeof(SInt) * num_range_offsets);

    out.write(reinterpret_cast<const char*>(&num_ranges), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(graph.hyperedge_ranges.data()), sizeof(PinRange) * num_ranges);
    const SInt num_vertex_weights = graph.vertex_weights.size();
    const SInt num_edge_weights   = graph.hyperedge_weights.size();
    out.write(reinterpret_cast<const char*>(&num_vertex_weights), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(graph.vertex_weights.data()), sizeof(SSInt) * num_vertex_weights);
    out.write(reinterpret_cast<const char*>(&num_edge_weights), sizeof(SInt));
    out.write(reinterpret_cast<const char*>(graph.hyperedge_weights.data()), sizeof(SSInt) * num_edge_weights);
}

Hypergraph SwapinHypergraphChunk(std::ifstream& in) {
    Hypergraph graph;

    in.read(reinterpret_cast<char*>(&graph.vertex_range.first), sizeof(SInt));
    in.read(reinterpret_cast<char*>(&graph.vertex_range.second), sizeof(SInt));

    SInt num_offsets       = 0;
    SInt num_pins          = 0;
    SInt num_range_offsets = 0;
    SInt num_ranges        = 0;

    in.read(reinterpret_cast<char*>(&num_offsets), sizeof(SInt));
    graph.hyperedge_offsets.resize(num_offsets);
    in.read(reinterpret_cast<char*>(graph.hyperedge_offsets.data()), sizeof(SInt) * num_offsets);

    in.read(reinterpret_cast<char*>(&num_pins), sizeof(SInt));
    graph.hyperedge_pins.resize(num_pins);
    in.read(reinterpret_cast<char*>(graph.hyperedge_pins.data()), sizeof(SInt) * num_pins);

    in.read(reinterpret_cast<char*>(&num_range_offsets), sizeof(SInt));
    graph.hyperedge_range_offsets.resize(num_range_offsets);
    in.read(reinterpret_cast<char*>(graph.hyperedge_range_offsets.data()), sizeof(SInt) * num_range_offsets);

    in.read(reinterpret_cast<char*>(&num_ranges), sizeof(SInt));
    graph.hyperedge_ranges.resize(num_ranges);
    in.read(reinterpret_cast<char*>(graph.hyperedge_ranges.data()), sizeof(PinRange) * num_ranges);
    SInt num_vertex_weights = 0, num_edge_weights = 0;
    in.read(reinterpret_cast<char*>(&num_vertex_weights), sizeof(SInt));
    graph.vertex_weights.resize(num_vertex_weights);
    in.read(reinterpret_cast<char*>(graph.vertex_weights.data()), sizeof(SSInt) * num_vertex_weights);
    in.read(reinterpret_cast<char*>(&num_edge_weights), sizeof(SInt));
    graph.hyperedge_weights.resize(num_edge_weights);
    in.read(reinterpret_cast<char*>(graph.hyperedge_weights.data()), sizeof(SSInt) * num_edge_weights);
    if (!in)
        throw IOError("truncated hypergraph temporary buffer");

    if (graph.hyperedge_offsets.empty()) {
        graph.hyperedge_offsets.push_back(0);
    }

    if (graph.hyperedge_range_offsets.empty()) {
        graph.hyperedge_range_offsets.push_back(0);
    }

    return graph;
}

PEID ComputeNumChunksOnPE(const PEID pe, const PEID size, const PEID num_chunks) {
    return num_chunks / size + (pe < num_chunks % size);
}

using Indices = std::vector<std::vector<std::pair<SInt, SInt>>>;

Indices ReadMyIndices(const PEID rank, const PEID size, const PGeneratorConfig& config) {
    const PEID num_chunks    = config.external.num_chunks;
    const PEID my_num_chunks = ComputeNumChunksOnPE(rank, size, num_chunks);

    Indices my_indices(my_num_chunks, std::vector<std::pair<SInt, SInt>>(num_chunks));

    for (PEID pe = 0; pe < size; ++pe) {
        const PEID pe_num_chunks = ComputeNumChunksOnPE(pe, size, num_chunks);

        const std::vector<SInt> pe_indices = [&] {
            std::vector<SInt> pe_indices(1ul * (num_chunks + 1) * pe_num_chunks);

            const std::string filename = BufferFilename(pe, config, true);
            std::ifstream     in(filename, std::ios_base::binary);
            in.read(reinterpret_cast<char*>(pe_indices.data()), sizeof(SInt) * pe_indices.size());

            return pe_indices;
        }();

        for (PEID to_chunk = rank; to_chunk < num_chunks; to_chunk += size) {
            for (PEID from_chunk = pe; from_chunk < num_chunks; from_chunk += size) {
                const PEID nth_chunk_on_pe = from_chunk / size;
                const SInt i               = nth_chunk_on_pe * (num_chunks + 1) + to_chunk;

                my_indices[to_chunk / size][from_chunk] = {pe_indices[i], pe_indices[i + 1]};
            }
        }
    }

    return my_indices;
}

Graph SwapinGraphChunk(
    const PEID chunk, const Indices& my_indices, const std::vector<SInt>& distribution, std::ifstream* aggregate_in,
    std::ofstream* aggregate_out, const PGeneratorConfig& config, MPI_Comm comm) {
    PEID size;
    PEID rank;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);

    const bool output_info = (rank == ROOT && !config.quiet);

    Edgelist edges;

    if (aggregate_in) {
        if (output_info) {
            std::cout << "reading aggregated buffer ... " << std::flush;
        }
        edges = SwapinAggregatedEdgelist(*aggregate_in);
    } else {
        const PEID my_nth_chunk = chunk / size;
        SInt       num_edges    = 0;
        for (PEID from_chunk = 0; from_chunk < config.external.num_chunks; ++from_chunk) {
            const auto& [first_edge, first_invalid_edge] = my_indices[my_nth_chunk][from_chunk];
            num_edges += first_invalid_edge - first_edge;
        }

        if (output_info) {
            std::cout << "allocating ... " << std::flush;
        }

        edges.reserve(num_edges);

        if (output_info) {
            std::cout << "reading ... " << std::flush;
        }

        {
            std::vector<std::ifstream> buffer_ins;
            buffer_ins.reserve(size);
            for (PEID pe = 0; pe < size; ++pe) {
                buffer_ins.emplace_back(BufferFilename(pe, config, false), std::ios_base::binary);
            }

            for (PEID from_chunk = 0; from_chunk < config.external.num_chunks; ++from_chunk) {
                const PEID pe = from_chunk % size;
                SwapinEdges(buffer_ins[pe], edges, my_indices[my_nth_chunk][from_chunk]);
            }
        }

        if (output_info) {
            std::cout << "filtering ... " << std::flush;
        }

        std::sort(edges.begin(), edges.end());

        auto it = std::unique(edges.begin(), edges.end());
        edges.erase(it, edges.end());
    }

    Graph graph;
    graph.representation      = GraphRepresentation::EDGE_LIST;
    graph.vertex_range.first  = distribution[chunk];
    graph.vertex_range.second = distribution[chunk + 1];
    graph.edges               = std::move(edges);

    if (!aggregate_in && aggregate_out) {
        if (output_info) {
            std::cout << "writing aggregated buffer ... " << std::flush;
        }

        SwapoutAggregatedGraphChunk(*aggregate_out, graph);
    }

    return graph;
}

template <typename Int>
std::pair<Int, Int> ComputeFirstLastElement(const Int rank, const Int size, const Int elements) {
    const Int div  = elements / size;
    const Int rem  = elements % size;
    const Int from = rank * div + std::min<Int>(rank, rem);
    const Int to   = from + ((rank < rem) ? div + 1 : div);
    return {from, to};
}

std::vector<SInt> CreateVertexDistribution(const SInt n, const PEID K) {
    std::vector<SInt> vertex_distribution(K + 1);
    for (PEID chunk = 0; chunk < K; ++chunk) {
        vertex_distribution[chunk + 1] = ComputeFirstLastElement<SInt>(chunk, K, n).second;
    }
    return vertex_distribution;
}

void RemoveBufferFiles(const PEID rank, const PGeneratorConfig& config, const bool output_info) {
    if (output_info) {
        std::cout << "Removing buffer files ... " << std::flush;
    }

    const std::string filename_index = BufferFilename(rank, config, true);
    std::remove(filename_index.c_str());

    const std::string filename_edges = BufferFilename(rank, config, false);
    std::remove(filename_edges.c_str());

    if (output_info) {
        std::cout << "OK" << std::endl;
    }
}

void RemoveAggregatedBufferFiles(const PEID rank, const PGeneratorConfig& config, const bool output_info) {
    if (rank != ROOT) {
        return;
    }

    if (output_info) {
        std::cout << "Removing aggregated buffer files ... " << std::flush;
    }

    for (PEID chunk = 0; chunk < config.external.num_chunks; ++chunk) {
        const std::string filename = AggregatedBufferFilename(chunk, config);
        std::remove(filename.c_str());
    }

    if (output_info) {
        std::cout << "OK" << std::endl;
    }
}

void RemoveHypergraphBufferFiles(
    const PEID rank, const PEID size, const PGeneratorConfig& config, const bool output_info) {
    if (output_info) {
        std::cout << "Removing hypergraph buffer files ... " << std::flush;
    }

    for (PEID chunk = rank; chunk < config.external.num_chunks; chunk += size) {
        const std::string filename = HypergraphChunkFilename(chunk, config);
        std::remove(filename.c_str());
    }

    if (output_info) {
        std::cout << "OK" << std::endl;
    }
}

GraphInfo DeduplicateEdges(
    GraphInfo info, PGeneratorConfig config, const Indices& my_indices, const std::vector<SInt>& vertex_distribution,
    MPI_Comm comm, SInt* hmetis_records) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const bool output_info = (rank == ROOT && !config.quiet);

    info.local_m = 0;
    info.local_n = 0;

    const std::string              agg_filename = AggregatedBufferFilename(rank, config);
    std::unique_ptr<std::ofstream> agg_out =
        config.external.cache_aggregated_chunks
            ? std::make_unique<std::ofstream>(agg_filename, std::ios_base::binary | std::ios_base::trunc)
            : nullptr;

    for (int chunk = rank; chunk < config.external.num_chunks; chunk += size) {
        if (output_info) {
            std::cout << "Counting edges (chunk " << chunk + 1 << "... / " << config.external.num_chunks << ") ... "
                      << std::flush;
        }

        Graph graph = SwapinGraphChunk(chunk, my_indices, vertex_distribution, nullptr, agg_out.get(), config, comm);
        info.local_n += graph.NumberOfLocalVertices();
        info.local_m += graph.NumberOfLocalEdges();
        if (hmetis_records) {
            *hmetis_records += CountHmetisGraphRecords(graph, false);
        }

        if (output_info) {
            std::cout << "OK" << std::endl;
        }
    }

    if (output_info) {
        std::cout << "Waiting for other PEs ... " << std::flush;
    }

    MPI_Barrier(comm);

    if (output_info) {
        std::cout << "OK" << std::endl;
    }

    return info;
}

std::pair<PGeneratorConfig, GraphInfo>
GenerateChunks(PGeneratorConfig config, const std::vector<SInt>& vertex_distribution, MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const bool output_error = (rank == ROOT);
    const bool output_info  = (rank == ROOT && !config.quiet);

    GraphInfo local_info;
    auto      generator_factory = CreateGeneratorFactory(config.generator);

    std::ofstream out_index;
    std::ofstream out_edges;

    if (!config.is_hypergraph) {
        out_index.open(BufferFilename(rank, config, true), std::ios_base::binary | std::ios_base::trunc);
        out_edges.open(BufferFilename(rank, config, false), std::ios_base::binary | std::ios_base::trunc);

        if (!out_index || !out_edges) {
            if (output_error) {
                std::cerr << "Error: cannot create files in " << config.external.tmp_directory << "\n";
            }
            MPI_Abort(comm, 1);
        }
    }

    SInt cur_edge_offset = 0;

    for (PEID chunk = rank; chunk < config.external.num_chunks; chunk += size) {
        try {
            config = generator_factory->NormalizeParameters(config, chunk, config.external.num_chunks, output_info);

            if (config.external.refuse_external_mode) {
                throw ConfigurationError("generator is not available in external mode");
            }
        } catch (ConfigurationError& ex) {
            if (output_error) {
                std::cerr << "Error: " << ex.what() << "\n";
            }
            MPI_Abort(comm, 1);
        }

        auto generator = generator_factory->Create(config, chunk, config.external.num_chunks);

        if (output_info) {
            std::cout << "Generating " << (config.is_hypergraph ? "hyperedges" : "edges") << " (" << (chunk + 1)
                      << "... / " << config.external.num_chunks << ") ... " << std::flush;
        }

        auto instance = generator->Generate(GraphRepresentation::EDGE_LIST)->Take();

        if (config.is_hypergraph) {
            const auto& graph = std::get<Hypergraph>(instance);
            local_info.local_n += graph.NumberOfLocalVertices();
            local_info.has_vertex_weights |= !graph.vertex_weights.empty();
            local_info.local_m += graph.NumberOfLocalHyperedges();
            local_info.local_pins += graph.NumberOfLocalPins();
            local_info.has_edge_weights |= !graph.hyperedge_weights.empty();

            if (output_info) {
                std::cout << "writing hypergraph to external buffer ... " << std::flush;
            }

            std::ofstream out_hypergraph(
                HypergraphChunkFilename(chunk, config), std::ios_base::binary | std::ios_base::trunc);

            if (!out_hypergraph) {
                if (output_error) {
                    std::cerr << "Error: cannot create hypergraph buffer file in " << config.external.tmp_directory
                              << "\n";
                }
                MPI_Abort(comm, 1);
            }

            SwapoutHypergraphChunk(out_hypergraph, graph);

            if (output_info) {
                std::cout << "OK" << std::endl;
            }

            continue;
        }

        auto& graph = std::get<Graph>(instance);
        local_info.local_n += graph.NumberOfLocalVertices();
        local_info.has_vertex_weights |= !graph.vertex_weights.empty();
        local_info.local_m += graph.NumberOfLocalEdges();

        if (local_info.has_edge_weights) {
            if (output_error) {
                std::cerr << "Error: edge weights are not supported in external mode\n";
            }
            MPI_Abort(comm, 1);
        }

        Edgelist edges = std::move(graph.edges);

        if (config.external.fix_reverse_edges) {
            if (output_info) {
                std::cout << "fixing reverse edges ... " << std::flush;
            }
            AddReverseEdges(edges);
        }

        if (config.external.fix_nonlocal_reverse_edges) {
            if (output_info) {
                std::cout << "fixing nonlocal reverse edges ... " << std::flush;
            }
            AddNonlocalReverseEdges(edges, graph.vertex_range);
        }

        if (output_info) {
            std::cout << "sorting edges ... " << std::flush;
        }

        std::sort(edges.begin(), edges.end());

        if (output_info) {
            std::cout << "writing to external buffer ... " << std::flush;
        }

        cur_edge_offset = SwapoutGraphChunk(out_index, out_edges, cur_edge_offset, edges, vertex_distribution, config);

        if (output_info) {
            std::cout << "OK" << std::endl;
        }
    }

    if (output_info) {
        std::cout << "Waiting for other PEs ... " << std::flush;
    }

    MPI_Barrier(comm);

    if (output_info) {
        std::cout << "OK" << std::endl;
    }

    return {config, local_info};
}
} // namespace

void GenerateExternalMemoryToDisk(PGeneratorConfig config, MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    ValidateIOConfiguration(config, rank, size);
    if (config.is_hypergraph && config.validate_simple_graph) {
        throw ConfigurationError("hypergraph validation requires in-memory generation");
    }

    const bool output_error = (rank == ROOT);
    const bool output_info  = (rank == ROOT && !config.quiet);

    if (output_info && config.print_header) {
        PrintHeader(config);
    }

    if (config.n == 0) {
        if (output_error) {
            std::cerr << "Error: external mode requires the number of nodes to be given in advance\n";
        }
        MPI_Abort(comm, 1);
    }

    auto vertex_distribution = CreateVertexDistribution(config.n, config.external.num_chunks);

    GraphInfo local_info;
    std::tie(config, local_info) = GenerateChunks(config, vertex_distribution, comm);

    Indices my_indices;
    if (!config.is_hypergraph) {
        my_indices = ReadMyIndices(rank, size, config);
    }

    const auto& formats = config.output_graph.formats;
    const bool count_hmetis = !config.is_hypergraph
                              && std::find(formats.begin(), formats.end(), FileFormat::HMETIS) != formats.end();
    const bool count_directed_hmetis = !config.is_hypergraph
        && std::find(formats.begin(), formats.end(), FileFormat::HMETIS_DIRECTED) != formats.end();
    SInt local_hmetis_records = 0;
    if (!config.is_hypergraph && (config.external.fix_reverse_edges || config.external.fix_nonlocal_reverse_edges
                                  || count_hmetis || count_directed_hmetis)) {
        auto* hmetis_records = count_hmetis ? &local_hmetis_records : nullptr;
        local_info = DeduplicateEdges(local_info, config, my_indices, vertex_distribution, comm, hmetis_records);
        if (config.external.cache_aggregated_chunks) {
            RemoveBufferFiles(rank, config, output_info);
        }
    }
    SInt global_hmetis_records = 0;
    if (count_hmetis) {
        MPI_Allreduce(&local_hmetis_records, &global_hmetis_records, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    }

    const GraphInfo global_info(local_info, comm);

    OutputGraphConfig out_config    = config.output_graph;
    const std::string base_filename = out_config.filename;

    for (std::size_t i = 0; i < out_config.formats.size(); ++i) {
        const FileFormat& format  = out_config.formats[i];
        const auto&       factory = GetGraphFormatFactory(format);

        if ((out_config.formats.size() > 1 && !factory->DefaultExtensions().empty()) || out_config.extension) {
            out_config.filename = base_filename + "." + factory->DefaultExtensions().front();
        }

        if (rank == ROOT) {
            if (std::ofstream out(out_config.filename); !out) {
                std::cerr << "Error: cannot write to " << out_config.filename << "\n";
                MPI_Abort(comm, 1);
            }
        }

        bool continue_with_next_pass = true;

        for (int pass = 0; continue_with_next_pass; ++pass) {
            SInt last_round_offset_n = 0;
            SInt last_round_offset_m = 0;

            std::unique_ptr<std::ifstream> agg_in = nullptr;

            if (!config.is_hypergraph) {
                const std::string agg_filename = AggregatedBufferFilename(rank, config);
                if (std::ifstream in(agg_filename, std::ios_base::binary); in) {
                    agg_in = std::make_unique<std::ifstream>(std::move(in));
                }
            }

            const PEID rounded_chunk_count = std::ceil(1.0 * config.external.num_chunks / size) * size;

            for (PEID chunk = rank; chunk < rounded_chunk_count; chunk += size) {
                if (output_info) {
                    std::cout << "Writing " << out_config.filename << " (pass " << pass + 1 << ", chunk " << chunk + 1
                              << "... / " << config.external.num_chunks << ") ... " << std::flush;
                }

                auto instance = [&]() -> GeneratedInstance {
                    if (chunk >= config.external.num_chunks) {
                        if (config.is_hypergraph) {
                            return Hypergraph{};
                        }
                        return Graph{};
                    }

                    if (config.is_hypergraph) {
                        std::ifstream in(HypergraphChunkFilename(chunk, config), std::ios_base::binary);

                        if (!in) {
                            if (output_error) {
                                std::cerr << "Error: cannot read hypergraph buffer file "
                                          << HypergraphChunkFilename(chunk, config) << "\n";
                            }
                            MPI_Abort(comm, 1);
                        }

                        return SwapinHypergraphChunk(in);
                    }

                    return SwapinGraphChunk(
                        chunk, my_indices, vertex_distribution, agg_in.get(), nullptr, config, comm);
                }();

                GraphInfo pass_info = global_info;
                if (count_hmetis && format == FileFormat::HMETIS) {
                    pass_info.global_m = global_hmetis_records;
                }
                std::visit(
                    [&](const auto& result) {
                        pass_info.local_n = result.NumberOfLocalVertices();
                        using Result = std::decay_t<decltype(result)>;
                        if constexpr (std::is_same_v<Result, Hypergraph>) {
                            pass_info.local_m = result.NumberOfLocalHyperedges();
                            pass_info.local_pins = result.NumberOfLocalPins();
                        } else {
                            pass_info.local_m = result.NumberOfLocalEdges();
                        }
                    },
                    instance);

                MPI_Exscan(&pass_info.local_n, &pass_info.offset_n, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
                MPI_Exscan(&pass_info.local_m, &pass_info.offset_m, 1, KAGEN_MPI_SINT, MPI_SUM, comm);

                pass_info.offset_n += last_round_offset_n;
                pass_info.offset_m += last_round_offset_m;

                SInt this_round_n = 0;
                SInt this_round_m = 0;

                MPI_Allreduce(&pass_info.local_n, &this_round_n, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
                MPI_Allreduce(&pass_info.local_m, &this_round_m, 1, KAGEN_MPI_SINT, MPI_SUM, comm);

                last_round_offset_n += this_round_n;
                last_round_offset_m += this_round_m;

                if (output_info) {
                    std::cout << "writing(m=" << this_round_m << "...) ... " << std::flush;
                }

                for (PEID pe = 0; pe < size; ++pe) {
                    MPI_Barrier(comm);

                    if (pe != rank) {
                        continue;
                    }

                    continue_with_next_pass = false;
                    if (chunk < config.external.num_chunks) {
                        auto writer = factory->CreateWriterForInstance(
                            out_config, instance, pass_info, chunk, config.external.num_chunks);
                        continue_with_next_pass = writer && writer->Write(pass, out_config.filename);
                    }
                }

                if (output_info) {
                    std::cout << "OK" << std::endl;
                }
            }

            MPI_Allreduce(MPI_IN_PLACE, &continue_with_next_pass, 1, MPI_C_BOOL, MPI_LOR, comm);
        }
    }

    if (config.is_hypergraph) {
        RemoveHypergraphBufferFiles(rank, size, config, output_info);
    } else {
        RemoveBufferFiles(rank, config, output_info);
        RemoveAggregatedBufferFiles(rank, config, output_info);
    }
}
} // namespace kagen
