/*******************************************************************************
 * include/generator_config.h
 *
 * Copyright (C) 2016-2017 Sebastian Lamm <lamm@ira.uka.de>
 *
 * All rights reserved. Published under the BSD-2 license in the LICENSE file.
 ******************************************************************************/
#pragma once

#include "kagen/kagen.h"

#include <sys/types.h>

#include <iostream>
#include <limits>
#include <ostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <variant>

namespace kagen {
//! Internal: the result of a generator whose kind is only known at runtime (e.g., the CLI or file input).
using GeneratedInstance = std::variant<Graph, Hypergraph>;

enum class OutputHeader {
    ALWAYS,
    ROOT,
    NEVER,
};

struct ImageMeshConfig {
    std::string          filename             = "";
    ImageMeshWeightModel weight_model         = ImageMeshWeightModel::RATIO;
    double               weight_multiplier    = 255.0;
    double               weight_offset        = 0.0;
    double               weight_min_threshold = 1.0;
    double               weight_max_threshold = std::numeric_limits<double>::max();
    SInt                 neighborhood         = 4;
    SInt                 max_grid_x           = 0;
    SInt                 max_grid_y           = 0;
    SInt                 grid_x               = 0;
    SInt                 grid_y               = 0;
    SInt                 cols_per_pe          = 0;
    SInt                 rows_per_pe          = 0;
};


std::unordered_map<std::string, HypergraphEdgeDistribution> GetHypergraphEdgeDistributionMap();
std::unordered_map<std::string, HypergraphVertexDistribution> GetHypergraphVertexDistributionMap();

struct InputGraphConfig {
    std::string       filename                            = "";
    FileFormat        format                              = FileFormat::EXTENSION;
    GraphDistribution distribution                        = GraphDistribution::BALANCE_VERTICES;
    std::string       explicit_distribution_filename      = "";
    bool              explicit_distribution_is_prefix_sum = false;
    int               width                               = 64;

    int vtx_width    = 64;
    int adjncy_width = 64;
    int vwgt_width   = 64;
    int adjwgt_width = 64;

    bool drop_vertex_weights = false;
    bool drop_edge_weights   = false;
    HypergraphEdgeDistribution hyperedge_distribution = HypergraphEdgeDistribution::BALANCE_EDGES;
    HypergraphVertexDistribution hypervertex_distribution = HypergraphVertexDistribution::BALANCE_VERTICES;
};

struct VertexWeightConfig {
    VertexWeightGeneratorType generator_type     = VertexWeightGeneratorType::DEFAULT;
    SInt                      weight_range_begin = 1;
    SInt                      weight_range_end   = 100;
};

struct EdgeWeightConfig {
    EdgeWeightGeneratorType generator_type     = EdgeWeightGeneratorType::DEFAULT;
    SInt                    weight_range_begin = 1;
    SInt                    weight_range_end   = 100;
};

struct OutputGraphConfig {
    std::string             filename    = "out";
    bool                    extension   = false;
    std::vector<FileFormat> formats     = {FileFormat::EDGE_LIST};
    bool                    formats_explicit = false; // Set by the CLI when -f is supplied.
    OutputHeader            header      = OutputHeader::ROOT;
    bool                    distributed = false;
    int                     width       = 64;

    int vtx_width    = 64;
    int adjncy_width = 64;
    int vwgt_width   = 64;
    int adjwgt_width = 64;
};

struct ExternalMemoryConfig {
    int         num_chunks    = 1;
    std::string tmp_directory = "/tmp";

    bool fix_reverse_edges          = false;
    bool fix_nonlocal_reverse_edges = false;
    bool sort_edges                 = false;

    bool cache_aggregated_chunks = true;

    bool refuse_external_mode = false;
};

// Probabilities used in the Graph500 benchmark
// https://graph500.org/?page_id=12
struct Graph500RMATDefaults {
    static constexpr double a = 0.57;
    static constexpr double b = 0.19;
    static constexpr double c = 0.19;
};
// Handles behavior of by hyperballs partially covered cells
enum class PartialCellMode : std::uint8_t {
    // Estimates number of vertices in cell covered by hyperball
    // Samples range from cell vertices containing estimated number of vertices
    EstimateByCoverageRange,

    // Estimates number of vertices in cell covered by hyperball
    // Samples that number of vertices in cell uniformly from cell vertices
    EstimateByCoverageFloyd,

    // Does distance checks for all vertices in cells
    // partially covered by hyperedge
    GenerateAndCheck
};

// Selects the CIGAM rank and edge-count generation strategy.
enum class CIGAMMode : uint8_t {
    // Paper-accurate implementation:
    // sample IID prestige values, sort them, and generate each block
    // according to the original CIGAM sampling algorithm.
    PAPER,

    // Scalable deterministic-quantile prestige profile with exact
    // binomial block counts.
    EXACT,

    // Scalable deterministic-quantile prestige profile with
    // Poissonized range counts.
    APPROX,
};

// Configuration for the generator.
struct PGeneratorConfig {
    // General settings
    bool            quiet                 = false; // Disable all console output
    bool            validate_simple_graph = false; // Validate that the result is a simple graph
    StatisticsLevel statistics_level      = StatisticsLevel::BASIC;
    bool            skip_postprocessing   = false;
    bool            print_header          = true;

    // External memory mode settings
    ExternalMemoryConfig external{};

    // Generator settings
    GeneratorType       generator;          // Generator type
    SInt                n          = 0;     // Number of nodes
    SInt                m          = 0;     // Number of edges
    SInt                k          = 0;     // Number of chunks
    double              p          = 0.0;   // Edge probability
    double              r          = 0.0;   // Edge radius
    bool                self_loops = false; // Allow self loops
    double              plexp      = 2.6;   // Power law exponent
    double              avg_degree = 0.0;   // Average degree
    double              thres      = 0.0;   // Clique threshold (RHG)
    bool                query_both = false; // Query strategy (RHG) -- should be set to false
    SInt                min_degree = 0.0;   // Minimum degree (BA)
    SInt                grid_x     = 0;     // Grid x dimension (Grid2D, Grid3D)
    SInt                grid_y     = 0;     // Grid y dimension (Grid2D, Grid3D)
    SInt                grid_z     = 0;     // Grid z dimension (Grid3D)
    bool                periodic   = false; // Use periodic boundary (Grid2D, Grid3D)
    int                 hp_floats  = 0;     // Use 80 bit floating point numbers for RHG generator, 0 for auto
    double              rmat_a     = Graph500RMATDefaults::a;
    double              rmat_b     = Graph500RMATDefaults::b;
    double              rmat_c     = Graph500RMATDefaults::c;
    bool                directed   = false;
    bool                permute    = false; // Permute node vertices
    bool                streaming  = false;
    GraphRedistribution redistribution =
        GraphRedistribution::BALANCE_VERTICES; // experimental feature: not all generators support all distribution
                                               // types and may resort to fall-back or fail when called with unsupported
                                               // distribution types
    bool scramble_ids = false;                 // Scramble vertex IDs as the Graph500 reference generator does (RMAT)

    double max_vertex_imbalance = 0.1; // RGG, RDG, RHG

    bool coordinates = false; // Store vertex coordinates

    // Image mesh generator settings
    ImageMeshConfig image_mesh{};

    // Settings for the static graph pseudo-generator
    InputGraphConfig input_graph{};

    // Settings for edge weight generation
    EdgeWeightConfig edge_weights{};

    // Settings for vertex weight generation
    VertexWeightConfig vertex_weights{};

    // Hashing / sampling settings
    int  seed        = 1;      // Seed for PRNG
    bool hash_sample = false;  // Use hash tryagain sampling
    bool use_binom   = false;  // Use binomial approximation to hypergeomtry
    SInt precision   = 32;     // Floating-point precision
    SInt base_size   = 1 << 8; // Sampler base size
    SInt hyp_base    = 1 << 8;

    // Edge weights

    OutputGraphConfig output_graph{};

    // Transformation of a generated graph into a hypergraph model
    HypergraphModel      hypergraph_model       = HypergraphModel::NONE;
    HypergraphNetWeights hypergraph_net_weights = HypergraphNetWeights::DEFAULT;

    // Hypergraphs
    bool debug         = false;
    bool is_hypergraph = false; // If true, the generator produces hyperedge_offsets
                                // hyperedge_pins instead of graph edges.
    SInt size_dist_pin_budget  = 0;
    SInt size_dist_lower_bound = 2;
    SInt size_dist_upper_bound =
        0; // Total expected number of pins for hypergraph. Controls hyperedge size distribution

    // Geometric Hypergraphs
    bool   random_radius             = false; // If true, sample random radii from distribution
    double min_hyperedge_radius      = -1.0;  // Minimum hyperedge radius for radius distribution (-1 symbolizes unset)
    double max_hyperedge_radius      = -1.0;  // Maximum hyperedge radius for radius distribution (-1 symbolizes unset)
    double hyperedge_radius_exponent = 2.5;   // Exponent
                                            // controlling hyperedge radius distributions TODO: Adapt for other distributions
    PartialCellMode partial_cell_mode =
        PartialCellMode::GenerateAndCheck; // Controls how cells partially covered by hyperball are generated
    double quantile = 0.95;                // Controls size of cells depending on hyperedge radius distribution

    double center_plexp = -1;               // Power law exponent for hyperedge center distribution in HRHG

    // Erdos Renyi

    double                   size_dist_alpha = 0.9; 
    std::vector<long double> size_probabilities;
    std::string              size_probabilities_file;
    std::vector<long double> size_expected_counts;
    std::string              size_expected_counts_file;
    double                   edge_budget             = 0.0;
    double                   size_decay              = 0.0;
    bool                     approx                  = false;
    // Exact-style Erdos-Renyi modes: keep counts exact (CountInt) while they fit comfortably in 128 bits and use
    // accurate logarithms beyond that (hgnm, hgnp exact; CIGAM exact and paper).
    bool                     hybrid_counts           = false;
    bool                     size_dist_deterministic = false;
    bool                     allow_duplicates        = false;

    // CIGAM specific parameters
    CIGAMMode                cigam_mode   = CIGAMMode::EXACT;
    double                   cigam_lambda = 0.0;
    std::vector<long double> cigam_c;
    std::vector<long double> cigam_breakpoints;
    std::vector<SInt>        cigam_sizes;

    /*
     * Sets config.k if k == 0 to PEID size, else does nothing.
     */
    void setChunkSizeIfMissing(PEID size) {
        if (this->k == 0) {
            this->k = static_cast<SInt>(size);
        }
    }
};

void PrintHeader(const PGeneratorConfig& config);

std::unordered_map<std::string, CIGAMMode> GetCIGAMModeMap();

std::ostream& operator<<(std::ostream& out, CIGAMMode mode);

std::unordered_map<std::string, OutputHeader> GetOutputHeaderMap();

std::ostream& operator<<(std::ostream& out, OutputHeader output_header);
std::ostream& operator<<(std::ostream& out, const PGeneratorConfig& config);

PGeneratorConfig CreateConfigFromString(const std::string& options_str, PGeneratorConfig config = {});

template <typename Enum>
std::string StringifyEnum(Enum value) {
    std::stringstream ss;
    ss << value;
    return ss.str();
}
} // namespace kagen
