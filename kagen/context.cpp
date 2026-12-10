#include "kagen/context.h"

#include "kagen/definitions.h"
#include "kagen/kagen.h"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <ios>
#include <sstream>
#include <unordered_set>

namespace kagen {
std::unordered_map<std::string, HypergraphEdgeDistribution> GetHypergraphEdgeDistributionMap() {
    return {
        {"balance-edges", HypergraphEdgeDistribution::BALANCE_EDGES},
        {"balance-pins", HypergraphEdgeDistribution::BALANCE_PINS}};
}

std::unordered_map<std::string, HypergraphVertexDistribution> GetHypergraphVertexDistributionMap() {
    return {
        {"balance-vertices", HypergraphVertexDistribution::BALANCE_VERTICES},
        {"balance-degrees", HypergraphVertexDistribution::BALANCE_DEGREES}};
}

std::unordered_map<std::string, OutputHeader> GetOutputHeaderMap() {
    return {
        {"always", OutputHeader::ALWAYS},
        {"root", OutputHeader::ROOT},
        {"never", OutputHeader::NEVER},
    };
}

std::ostream& operator<<(std::ostream& out, OutputHeader output_header) {
    switch (output_header) {
        case OutputHeader::ALWAYS:
            return out << "always";

        case OutputHeader::ROOT:
            return out << "root";

        case OutputHeader::NEVER:
            return out << "never";
    }

    return out << "<invalid>";
}

std::ostream& printGeneralParams(std::ostream& out, const PGeneratorConfig& config) {
    out << "General Parameters:\n";
    out << "  Seed:                               " << config.seed << "\n";
    out << "  Generate coordinates:               " << (config.coordinates ? "yes" : "no") << "\n";
    out << "  Execution mode:                     "
        << (config.external.num_chunks > 1 ? "external memory" : "internal memory") << "\n";
    if (config.external.num_chunks > 1) {
        out << "  Temporary directory:                " << config.external.tmp_directory << "\n";
        out << "  Sort edges:                         " << (config.external.sort_edges ? "yes" : "no") << "\n";
    } else {
        out << "  Validate generated graph:           " << (config.validate_simple_graph ? "yes" : "no") << "\n";
        out << "  Statistics level:                   " << config.statistics_level << "\n";
    }
    if (config.hypergraph_model != HypergraphModel::NONE) {
        out << "  Hypergraph model:                   " << config.hypergraph_model << " (net weights: "
            << config.hypergraph_net_weights << ")\n";
    }
    out << "-------------------------------------------------------------------------------\n";
    return out;
}
std::ostream& printGNMData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Number of edges:                    " << config.m << "\n";
    out << "  Self loops:                         " << (config.self_loops ? "yes" : "no") << "\n";
    out << "  Graph type:                         "
        << (config.generator == GeneratorType::GNM_DIRECTED ? "directed" : "undirected") << "\n";
    return out;
}

std::ostream& printGNPData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Edge probability:                   " << config.p << "\n";
    out << "  Self loops:                         " << (config.self_loops ? "yes" : "no") << "\n";
    out << "  Graph type:                         "
        << (config.generator == GeneratorType::GNP_DIRECTED ? "directed" : "undirected") << "\n";
    return out;
}

std::ostream& printRGGData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << (config.n == 0 ? "auto" : std::to_string(config.n)) << "\n";
    out << "  Number of edges:                    " << (config.m == 0 ? "auto" : std::to_string(config.m)) << "\n";
    out << "  Edge radius:                        " << (config.r == 0.0 ? "auto" : std::to_string(config.r)) << "\n";
    return out;
}

std::ostream& printHRHGData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Power-law exponent:                 " << config.plexp << "\n";
    out << "  Number of vertices:                 " << (config.n == 0 ? "auto" : std::to_string(config.n)) << "\n";
    out << "  Number of edges:                    " << (config.m == 0 ? "auto" : std::to_string(config.m)) << "\n";
    out << "  Average degree:                     "
        << (config.avg_degree == 0.0 ? "auto" : std::to_string(config.avg_degree)) << "\n";
    out << "  High-precision floating points:     ";
    if (config.hp_floats == 0) {
        out << "auto";
    } else if (config.hp_floats == -1) {
        out << "no";
    } else {
        out << "yes";
    }
    out << "\n";
    
    out << "  Hypergraph:                         yes\n";
    out << "  Partial cell mode:                  ";
    switch (config.partial_cell_mode) {
        case PartialCellMode::GenerateAndCheck:
            out << "exact\n";
            break;
        case PartialCellMode::EstimateByCoverageFloyd:
            out << "approx-floyd\n";
            break;
        case PartialCellMode::EstimateByCoverageRange:
            out << "approx-range\n";
            break;
    }
    return out;
}

std::ostream& printHRGGData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Hyperedge distribution exponent:    " << config.hyperedge_radius_exponent << "\n";
    out << "  Hypergraph:                         yes\n";
    out << "  Partial cell mode:                  ";
    switch (config.partial_cell_mode) {
        case PartialCellMode::GenerateAndCheck:
            out << "exact\n";
            break;
        case PartialCellMode::EstimateByCoverageFloyd:
            out << "approx-floyd\n";
            break;
        case PartialCellMode::EstimateByCoverageRange:
            out << "approx-range\n";
            break;
    }
    return out;
}

std::ostream& printHGNMData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Number of edges:                    " << config.m << "\n";
    out << "  Graph type:                         "
        << "hyper_gnm" << "\n";
    return out;
}

std::ostream& printHGNPData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Min/Max Hyperedge sizes:            " << config.size_dist_lower_bound << '/' << config.size_dist_upper_bound << "\n";
    return out;
}

std::ostream& printCIGAMData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Number of sizes:                    " << (config.cigam_sizes.size() !=0 ? config.cigam_sizes.size(): config.size_dist_upper_bound-config.size_dist_lower_bound) << "\n";
    out << "  Number of breakpoints:              " << config.cigam_breakpoints.size() << "\n";
    out << "  Lambda:                             " << config.cigam_lambda << "\n";
    return out;
}

std::ostream& printRDGData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Periodic boundary condition:        " << (config.periodic ? "yes" : "no") << "\n";
    return out;
}

std::ostream& printGridCommonData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Grid y:                             " << config.grid_y << "\n";
    out << "  Grid x:                             " << config.grid_x << "\n";
    out << "  Number of edges:                    " << (config.m == 0 ? "auto" : std::to_string(config.m)) << "\n";
    out << "  Edge probability:                   " << (config.p == 0.0 ? "auto" : std::to_string(config.p)) << "\n";
    out << "  Periodic boundary:                  " << (config.periodic ? "yes" : "no") << "\n";
    return out;
}

std::ostream& printPathDirectedData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Periodic boundary condition:        " << (config.periodic ? "yes" : "no") << "\n";
    out << "  Permute vertices:                   " << (config.permute ? "yes" : "no") << "\n";
    return out;
}

std::ostream& printBAData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Minimum degree:                     " << config.min_degree << "\n";
    out << "  Self loops:                         " << (config.self_loops ? "yes" : "no") << "\n";
    out << "  Graph type:                         " << (config.directed ? "directed" : "undirected") << "\n";
    return out;
}

std::ostream& printKroneckerData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Number of edges:                    " << config.m << "\n";
    out << "  Self loops:                         " << (config.self_loops ? "yes" : "no") << "\n";
    return out;
}

std::ostream& printRHGData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Power-law exponent:                 " << config.plexp << "\n";
    out << "  Number of vertices:                 " << (config.n == 0 ? "auto" : std::to_string(config.n)) << "\n";
    out << "  Number of edges:                    " << (config.m == 0 ? "auto" : std::to_string(config.m)) << "\n";
    out << "  Average degree:                     "
        << (config.avg_degree == 0.0 ? "auto" : std::to_string(config.avg_degree)) << "\n";
    out << "  High-precision floating points:     ";
    if (config.hp_floats == 0) {
        out << "auto";
    } else if (config.hp_floats == -1) {
        out << "no";
    } else {
        out << "yes";
    }
    out << "\n";
    return out;
}

std::ostream& printRMATData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Number of vertices:                 " << config.n << "\n";
    out << "  Number of edges:                    " << config.m << "\n";
    out << "  Probabilities:                      " << std::setprecision(3) << std::fixed << config.rmat_a << " / "
        << config.rmat_b << " / " << config.rmat_c << " / " << 1.0 - config.rmat_a - config.rmat_b - config.rmat_c
        << "\n";
    out << "  Scramble vertex IDs:                " << (config.scramble_ids ? "yes" : "no") << "\n";
    out << "  Self loops:                         " << (config.self_loops ? "yes" : "no") << "\n";
    out << "  Graph type:                         " << (config.directed ? "directed" : "undirected") << "\n";
    return out;
}

std::ostream& printIMAGE_MESHData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Input image:                        " << config.image_mesh.filename << "\n";
    out << "  Weight model:                       " << config.image_mesh.weight_model << " (x "
        << config.image_mesh.weight_multiplier << ", + " << config.image_mesh.weight_offset << ")\n";
    out << "  Weight threshold:                   " << config.image_mesh.weight_min_threshold
        << " <= <weight> <= " << config.image_mesh.weight_max_threshold << "\n";
    out << "  Grid size:                          "
        << (config.image_mesh.max_grid_x == 0 ? "auto" : std::to_string(config.image_mesh.max_grid_x)) << " x "
        << (config.image_mesh.max_grid_y == 0 ? "auto" : std::to_string(config.image_mesh.max_grid_y)) << "\n";
    if (config.image_mesh.grid_x != 0 || config.image_mesh.grid_y != 0) {
        out << "    Only use top-left subgrid:        "
            << (config.image_mesh.grid_x == 0 ? "auto" : std::to_string(config.image_mesh.grid_x)) << " x "
            << (config.image_mesh.grid_y == 0 ? "auto" : std::to_string(config.image_mesh.grid_y)) << "\n";
    }
    out << "  Subgrid assigned to each PE:        "
        << (config.image_mesh.cols_per_pe == 0 ? "auto" : std::to_string(config.image_mesh.cols_per_pe)) << " x "
        << (config.image_mesh.rows_per_pe == 0 ? "auto" : std::to_string(config.image_mesh.rows_per_pe)) << "\n";
    return out;
}

std::ostream& printFILEData(std::ostream& out, const PGeneratorConfig& config) {
    out << "  Input file:                         " << config.input_graph.filename << "\n";
    out << "  File format:                        " << config.input_graph.format
        << " [vwgt: " << (config.input_graph.drop_vertex_weights ? "drop" : "keep")
        << ", adjwgt: " << (config.input_graph.drop_edge_weights ? "drop" : "keep") << "]\n";
    out << "  Distribution:                       " << config.input_graph.distribution << "\n";
    return out;
}

std::ostream& printGeneratorData(std::ostream& out, const PGeneratorConfig& config) {
    out << "Generator Parameters:\n";
    out << "  Generator:                          " << config.generator << "\n";
    switch (config.generator) {
        case GeneratorType::GNM_DIRECTED:
        case GeneratorType::GNM_UNDIRECTED:
            printGNMData(out, config);
            break;

        case GeneratorType::GNP_DIRECTED:
        case GeneratorType::GNP_UNDIRECTED:
            printGNPData(out, config);
            break;

        case GeneratorType::RGG_2D:
        case GeneratorType::RGG_3D:
            printRGGData(out, config);
            break;

        case GeneratorType::HRGG_2D:
            printHRGGData(out, config);
            break;

        case GeneratorType::H_RHG:
            printHRHGData(out, config);
            break;

        case GeneratorType::H_GNM:
            printHGNMData(out, config);
            break;

        case GeneratorType::H_GNP:
            printHGNPData(out, config);
            break;
        case GeneratorType::CIGAM:
            printCIGAMData(out, config);
            break;

        case GeneratorType::RDG_2D:
        case GeneratorType::RDG_3D:
            printRDGData(out, config);
            break;

        case GeneratorType::GRID_3D:
            out << "  Grid z:                             " << config.grid_z << "\n";
            // intentional fall through

        case GeneratorType::GRID_2D:
            printGridCommonData(out, config);
            break;

        case GeneratorType::PATH_DIRECTED:
            printPathDirectedData(out, config);
            break;

        case GeneratorType::BA:
            printBAData(out, config);
            break;

        case GeneratorType::KRONECKER:
            printKroneckerData(out, config);
            break;

        case GeneratorType::RHG:
            printRHGData(out, config);
            break;

        case GeneratorType::RMAT:
            printRMATData(out, config);
            break;

        case GeneratorType::IMAGE_MESH:
            printIMAGE_MESHData(out, config);
            break;

        case GeneratorType::FILE:
            printFILEData(out, config);
            break;
    }
    return out;
}

std::ostream& operator<<(std::ostream& out, const PGeneratorConfig& config) {
    printGeneralParams(out, config);
    printGeneratorData(out, config);

    // RMAT does not use chunks
    if (config.generator != GeneratorType::RMAT && config.generator != GeneratorType::IMAGE_MESH
        && config.generator != GeneratorType::FILE) {
        if (config.k == 0) {
            out << "  Number of chunks:                   auto\n";
        } else {
            out << "  Number of chunks:                   " << config.k << "\n";
        }
    }
    out << "-------------------------------------------------------------------------------\n";

    if (!config.output_graph.formats.empty()) {
        out << "IO Parameters:\n";
        out << "  Filename:                           " << config.output_graph.filename
            << (config.output_graph.extension ? ".*" : "") << "\n";

        out << "  Output formats:                     " << config.output_graph.formats.front();
        for (std::size_t i = 1; i < config.output_graph.formats.size(); ++i) {
            out << ", " << config.output_graph.formats[i];
        }
        out << "\n";
        out << "  Output header:                      " << config.output_graph.header << "\n";
        out << "  Distributed output:                 " << (config.output_graph.distributed ? "yes" : "no") << "\n";
        out << "  Data type width:                    "
            << (config.output_graph.width == 0 ? "format dependent"
                                               : std::to_string(config.output_graph.width) + " bits")
            << "\n";
        out << "-------------------------------------------------------------------------------\n";
    }

    return out << std::flush;
}

void PrintHeader(const PGeneratorConfig& config) {
    std::cout << "###############################################################################\n";
    std::cout << "#                         _  __      ____                                     #\n";
    std::cout << "#                        | |/ /__ _ / ___| ___ _ __                           #\n";
    std::cout << "#                        | ' // _` | |  _ / _ \\ '_ \\                          #\n";
    std::cout << "#                        | . \\ (_| | |_| |  __/ | | |                         #\n";
    std::cout << "#                        |_|\\_\\__,_|\\____|\\___|_| |_|                         #\n";
    std::cout << "#                         Karlsruhe Graph Generation                          #\n";
    std::cout << "#                                                                             #\n";
    std::cout << "###############################################################################\n";
    std::cout << config;
}

namespace {
using Options = std::unordered_map<std::string, std::string>;

// Parse a string such as 'key1=value1;key2=value2;key3;key4'.
// Note that all occurences of '-' in a key are replaced with '_'.
Options ParseOptionString(const std::string& options) {
    std::istringstream toker(options);
    std::string        pair;
    Options            result;

    while (std::getline(toker, pair, ';')) {
        const auto eq_pos = pair.find('=');
        if (eq_pos == std::string::npos) { // No equal sign -> Option is a flag
            std::replace(pair.begin(), pair.end(), '-', '_');
            result[pair] = "1";
        } else {
            std::string key = pair.substr(0, eq_pos);
            std::replace(key.begin(), key.end(), '-', '_');
            const std::string value = pair.substr(eq_pos + 1);
            result[key]             = value;
        }
    }

    return result;
}
} // namespace

PGeneratorConfig CreateConfigFromString(const std::string& options_str, PGeneratorConfig config) {
    const auto options = ParseOptionString(options_str);

    // Used to decide whether a boolean value is true
    auto is_true_value = [](const std::string& value) {
        return value == "1" || value == "true" || value == "yes";
    };

    // store all option keys
    std::unordered_set<std::string> option_keys;
    for (const auto& [key, value]: options) {
        option_keys.insert(key);
    }

    // Select the generator type, throw an exception if the type not specified
    const GeneratorType type = [&] {
        const auto type_map = GetGeneratorTypeMap();

        // If there is a type key, use it to select the graph model
        const auto type_key_it = options.find("type");
        if (type_key_it != options.end()) {
            const std::string type_name = type_key_it->second;
            const auto        type_it   = type_map.find(type_name);
            if (type_it == type_map.end()) {
                throw std::runtime_error("invalid generator type");
            } else {
                option_keys.erase("type");
                return type_it->second;
            }
        }

        // Otherwise, scan for flags that match a graph model
        for (const auto& [key, value]: options) {
            // Only look for flags / boolean entries
            if (!is_true_value(value)) {
                continue;
            }

            // Check if the key names a graph model
            const auto type_it = type_map.find(key);
            if (type_it != type_map.end()) {
                option_keys.erase(key);
                return type_it->second;
            }
        }

        throw std::runtime_error("no generator type specified");
    }();

    auto generic_get_or_default = [&](const std::string& option, const auto& default_value, auto&& parser) {
        const auto it = options.find(option);
        if (it == options.end()) {
            return default_value;
        } else {
            option_keys.erase(option);
            return parser(it->second);
        }
    };

    auto get_sint_or_default = [&](const std::string& option, const SInt default_value = 0) {
        return generic_get_or_default(
            option, default_value, [](const std::string& value) { return std::stoull(value); });
    };

    auto get_hpfloat_or_default = [&](const std::string& option, const HPFloat default_value = 0.0) {
        return generic_get_or_default(
            option, default_value, [](const std::string& value) { return std::stold(value); });
    };

    auto get_bool_or_default = [&](const std::string& option, const bool default_value = false) {
        return generic_get_or_default(option, default_value, is_true_value);
    };

    auto get_string_or_default = [&](const std::string& option, const std::string& default_value = "") {
        return generic_get_or_default(option, default_value, [](const std::string& value) { return value; });
    };

    auto get_power_of_two_or_default = [&](const std::string& log_option, const std::string& option,
                                           const SInt default_value = 0) {
        if (options.count(log_option)) {
            return 1ull << get_sint_or_default(log_option); // default value never used
        }
        return get_sint_or_default(option, default_value);
    };

    config.generator     = type;
    config.is_hypergraph = type == GeneratorType::HRGG_2D || type == GeneratorType::H_RHG
                           || type == GeneratorType::H_GNM || type == GeneratorType::H_GNP
                           || type == GeneratorType::CIGAM;
    config.n           = get_power_of_two_or_default("N", "n");
    config.m           = get_power_of_two_or_default("M", "m");
    config.k           = get_sint_or_default("k");
    config.seed        = get_sint_or_default("seed", config.seed);
    config.p           = get_hpfloat_or_default("prob", get_hpfloat_or_default("p"));
    config.r           = get_hpfloat_or_default("radius", get_hpfloat_or_default("r"));
    // Graph generators keep their previous default of 0; hypergraph generators default to the base config.
    config.plexp       = get_hpfloat_or_default(
        "gamma", get_hpfloat_or_default("g", config.is_hypergraph ? config.plexp : 0.0));
    config.periodic    = get_bool_or_default("periodic");
    config.avg_degree  = get_hpfloat_or_default("avg_degree", get_hpfloat_or_default("d"));
    config.min_degree  = get_sint_or_default("min_degree", get_sint_or_default("d"));
    config.grid_x      = get_sint_or_default("grid_x", get_sint_or_default("x"));
    config.grid_y      = get_sint_or_default("grid_y", get_sint_or_default("y"));
    config.grid_z      = get_sint_or_default("grid_z", get_sint_or_default("z"));
    config.rmat_a      = get_hpfloat_or_default("rmat_a", get_hpfloat_or_default("a", Graph500RMATDefaults::a));
    config.rmat_b      = get_hpfloat_or_default("rmat_b", get_hpfloat_or_default("b", Graph500RMATDefaults::b));
    config.rmat_c      = type == GeneratorType::CIGAM
                             ? get_hpfloat_or_default("rmat_c", config.rmat_c)
                             : get_hpfloat_or_default("rmat_c", get_hpfloat_or_default("c", Graph500RMATDefaults::c));
    config.coordinates = get_bool_or_default("coordinates");
    config.permute     = get_bool_or_default("permute");
    config.directed    = get_bool_or_default("directed");

    config.scramble_ids = get_bool_or_default("scramble_ids");
    if (config.is_hypergraph) {
        // Accept CLI spellings (hyphens are normalized above) and config-field aliases.
        // Unlike the legacy scalar parsers, consume each value completely.
        auto option_key = [&](std::initializer_list<const char*> names) {
            std::string result;
            for (const auto* name: names) {
                if (options.count(name)) {
                    if (!result.empty()) {
                        throw std::invalid_argument("conflicting options: " + result + " and " + name);
                    }
                    result = name;
                }
            }
            return result;
        };
        auto parse_unsigned = [](const std::string& value) -> SInt {
            const auto first = value.find_first_not_of(" \t\r\n");
            if (first == std::string::npos || value[first] == '-') {
                throw std::invalid_argument("expected an unsigned integer: " + value);
            }
            std::size_t end;
            const auto  result = std::stoull(value, &end);
            if (value.find_first_not_of(" \t\r\n", end) != std::string::npos) {
                throw std::invalid_argument("invalid unsigned integer: " + value);
            }
            return result;
        };
        auto parse_float = [](const std::string& value) -> long double {
            std::size_t end;
            const auto  result = std::stold(value, &end);
            if (!std::isfinite(result) || value.find_first_not_of(" \t\r\n", end) != std::string::npos) {
                throw std::invalid_argument("expected a finite number: " + value);
            }
            return result;
        };
        auto parse_bool = [](const std::string& value) {
            if (value == "true" || value == "yes" || value == "1")
                return true;
            if (value == "false" || value == "no" || value == "0")
                return false;
            throw std::invalid_argument("expected a boolean: " + value);
        };
        auto read = [&](std::initializer_list<const char*> names, auto& destination, auto&& parse) {
            const auto key = option_key(names);
            if (!key.empty()) {
                destination = parse(options.at(key));
                option_keys.erase(key);
            }
            return !key.empty();
        };
        auto read_list = [&](std::initializer_list<const char*> names, auto& destination, auto&& parse) {
            return read(names, destination, [&](const std::string& value) {
                using Vector = std::decay_t<decltype(destination)>;
                Vector             result;
                std::istringstream input(value);
                std::string        element;
                if (value.empty() || value.back() == ',')
                    throw std::invalid_argument("empty list element");
                while (std::getline(input, element, ','))
                    result.push_back(parse(element));
                return result;
            });
        };
        auto read_budget = [&](std::initializer_list<const char*> names, std::initializer_list<const char*> log_names,
                               auto& destination, auto&& parse) {
            const bool exact    = read(names, destination, parse);
            const auto log_name = option_key(log_names);
            if (!log_name.empty()) {
                if (exact)
                    throw std::invalid_argument("conflicting exact and logarithmic budget");
                const auto exponent = parse_unsigned(options.at(log_name));
                using Value         = std::decay_t<decltype(destination)>;
                if (exponent >= static_cast<SInt>(
                        std::numeric_limits<Value>::max_exponent == 0 ? std::numeric_limits<Value>::digits
                                                                      : std::numeric_limits<Value>::max_exponent)) {
                    throw std::invalid_argument("budget exponent is outside the supported range");
                }
                if constexpr (std::is_integral_v<Value>)
                    destination = Value{1} << exponent;
                else
                    destination = std::ldexp(Value{1}, static_cast<int>(exponent));
                option_keys.erase(log_name);
                return true;
            }
            return exact;
        };

        read({"validate", "validate_simple_graph"}, config.validate_simple_graph, parse_bool);
        read({"quiet"}, config.quiet, parse_bool);
        read({"debug"}, config.debug, parse_bool);
        if (options.count("fixed_radius") && (options.count("r") || options.count("radius"))) {
            throw std::invalid_argument("conflicting fixed radius options");
        }
        const bool fixed_radius =
            read({"fixed_radius"}, config.r, parse_float) || options.count("r") || options.count("radius");
        read({"allow_duplicate_hyperedges", "allow_duplicates"}, config.allow_duplicates, parse_bool);
        read({"approx"}, config.approx, parse_bool);
        read({"hybrid", "hybrid_counts"}, config.hybrid_counts, parse_bool);
        if (config.hybrid_counts && config.approx) {
            throw std::invalid_argument("conflicting hybrid and approx options");
        }
        if (options.count("exact")) {
            if (options.count("approx"))
                throw std::invalid_argument("conflicting exact and approx options");
            config.approx = !parse_bool(options.at("exact"));
            option_keys.erase("exact");
        }
        const bool lower =
            read({"lower_size_bound", "size_dist_lower_bound", "l"}, config.size_dist_lower_bound, parse_unsigned);
        const bool upper =
            read({"upper_size_bound", "size_dist_upper_bound", "u"}, config.size_dist_upper_bound, parse_unsigned);
        if (config.size_dist_lower_bound < 2
            || (config.size_dist_upper_bound && config.size_dist_upper_bound < config.size_dist_lower_bound)) {
            throw std::invalid_argument("hyperedge size bounds must satisfy 2 <= lower <= upper");
        }
        read({"alpha", "decay", "size_dist_alpha"}, config.size_dist_alpha, parse_float);
        read(
            {"deterministic_size_distribution", "size_dist_deterministic"}, config.size_dist_deterministic, parse_bool);
        read({"size_decay", "sd"}, config.size_decay, parse_float);
        read_list({"size_probs", "size_probabilities"}, config.size_probabilities, parse_float);
        read_list({"size_expected", "size_expected_counts"}, config.size_expected_counts, parse_float);
        config.size_probabilities_file = get_string_or_default(
            "size_probs_file", get_string_or_default("size_probabilities_file", config.size_probabilities_file));
        config.size_expected_counts_file = get_string_or_default(
            "size_expected_file", get_string_or_default("size_expected_counts_file", config.size_expected_counts_file));
        read_budget({"edge_budget", "eb"}, {"EB", "log_edge_budget"}, config.edge_budget, parse_float);
        const bool pin_budget = read_budget(
            {"pin_budget", "size_dist_pin_budget"}, {"PB", "log_pin_budget"}, config.size_dist_pin_budget,
            parse_unsigned);

        const bool min_radius =
            read({"minr", "radius_lower_bound", "min_hyperedge_radius"}, config.min_hyperedge_radius, parse_float);
        const bool max_radius =
            read({"maxr", "radius_upper_bound", "max_hyperedge_radius"}, config.max_hyperedge_radius, parse_float);
        if ((min_radius && lower) || (max_radius && upper)) {
            throw std::invalid_argument("specify radius bounds or expected size bounds, not both");
        }
        const bool radius_exponent =
            read({"radius_exponent", "hyperedge_radius_exponent"}, config.hyperedge_radius_exponent, parse_float);
        read({"random_radius"}, config.random_radius, parse_bool);
        if (radius_exponent && pin_budget) {
            throw std::invalid_argument("specify a radius exponent or a pin budget, not both");
        }
        if (radius_exponent || pin_budget)
            config.random_radius = true;
        if ((type == GeneratorType::HRGG_2D || type == GeneratorType::H_RHG) && fixed_radius && config.random_radius) {
            throw std::invalid_argument("specify a fixed radius or a radius distribution, not both");
        }
        read({"rq", "radius_quantile", "quantile"}, config.quantile, parse_float);
        read({"center_g", "center_plexp"}, config.center_plexp, parse_float);
        if (config.quantile < 0 || config.quantile > 1)
            throw std::invalid_argument("radius quantile must be in [0, 1]");

        const auto cell_mode = get_string_or_default("partial_cell_mode");
        if (!cell_mode.empty()) {
            if (cell_mode == "exact" || cell_mode == "generate_and_check")
                config.partial_cell_mode = PartialCellMode::GenerateAndCheck;
            else if (cell_mode == "range" || cell_mode == "approx_range")
                config.partial_cell_mode = PartialCellMode::EstimateByCoverageRange;
            else if (cell_mode == "floyd" || cell_mode == "approx_floyd")
                config.partial_cell_mode = PartialCellMode::EstimateByCoverageFloyd;
            else
                throw std::invalid_argument("invalid partial_cell_mode: " + cell_mode);
        }
        if (options.count("approx_range") && options.count("approx_floyd")) {
            throw std::invalid_argument("conflicting geometric approximation modes");
        }
        if (get_bool_or_default("approx_range"))
            config.partial_cell_mode = PartialCellMode::EstimateByCoverageRange;
        if (get_bool_or_default("approx_floyd"))
            config.partial_cell_mode = PartialCellMode::EstimateByCoverageFloyd;
        if (options.count("exact") && parse_bool(options.at("exact")))
            config.partial_cell_mode = PartialCellMode::GenerateAndCheck;

        const auto mode_key = option_key({"mode", "cigam_mode"});
        if (!mode_key.empty()) {
            const auto modes = GetCIGAMModeMap();
            const auto it    = modes.find(options.at(mode_key));
            if (it == modes.end())
                throw std::invalid_argument("invalid CIGAM mode");
            config.cigam_mode = it->second;
            option_keys.erase(mode_key);
        }
        read({"lambda", "cigam_lambda"}, config.cigam_lambda, parse_float);
        read_list({"c", "cigam_c"}, config.cigam_c, parse_float);
        read_list({"breakpoints", "cigam_breakpoints"}, config.cigam_breakpoints, parse_float);
        const bool sizes = read_list({"sizes", "cigam_sizes"}, config.cigam_sizes, parse_unsigned);
        if (sizes && (lower || upper))
            throw std::invalid_argument("specify sizes or size bounds, not both");
        for (const auto size: config.cigam_sizes) {
            if (size < 2 || (config.n && size > config.n))
                throw std::invalid_argument("hyperedge size outside [2, n]");
        }
        if (type == GeneratorType::H_GNM && sizes)
            throw std::invalid_argument("hgnm uses size bounds rather than an explicit sizes list");
        if (type == GeneratorType::H_GNP
            && std::adjacent_find(config.cigam_sizes.begin(), config.cigam_sizes.end(), std::greater_equal<>{})
                   != config.cigam_sizes.end())
            throw std::invalid_argument("hgnp sizes must be strictly increasing and free of duplicates");
        if (options.count("hp_floats")) {
            config.hp_floats = parse_bool(options.at("hp_floats")) ? 1 : -1;
            option_keys.erase("hp_floats");
        }
        if (get_bool_or_default("no_hp_floats"))
            config.hp_floats = -1;
    }

    if (config.generator == GeneratorType::IMAGE_MESH) {
        const std::string filename = get_string_or_default("filename");
        if (filename.empty()) {
            throw std::runtime_error("missing filename");
        }
        config.image_mesh.filename = filename;

        config.image_mesh.weight_multiplier =
            get_hpfloat_or_default("weight_multiplier", config.image_mesh.weight_multiplier);
        config.image_mesh.weight_offset = get_hpfloat_or_default("weight_offset", config.image_mesh.weight_offset);
        config.image_mesh.weight_min_threshold =
            get_hpfloat_or_default("min_weight_threshold", config.image_mesh.weight_min_threshold);
        config.image_mesh.weight_max_threshold =
            get_hpfloat_or_default("max_weight_threshold", config.image_mesh.weight_max_threshold);
        config.image_mesh.neighborhood = get_sint_or_default("neighborhood", config.image_mesh.neighborhood);
        config.image_mesh.max_grid_x   = get_sint_or_default("max_grid_x", config.image_mesh.max_grid_x);
        config.image_mesh.max_grid_y   = get_sint_or_default("max_grid_y", config.image_mesh.max_grid_y);
        config.image_mesh.grid_x       = get_sint_or_default("grid_x", config.image_mesh.grid_x);
        config.image_mesh.grid_y       = get_sint_or_default("grid_y", config.image_mesh.grid_y);
        config.image_mesh.cols_per_pe  = get_sint_or_default("cols_per_pe", config.image_mesh.cols_per_pe);
        config.image_mesh.rows_per_pe  = get_sint_or_default("rows_per_pe", config.image_mesh.rows_per_pe);

        const auto        weight_models = GetImageMeshWeightModelMap();
        const std::string weight_model_name =
            get_string_or_default("weight_model", StringifyEnum(config.image_mesh.weight_model));
        const auto weight_model_it = weight_models.find(weight_model_name);
        if (weight_model_it == weight_models.end()) {
            throw std::runtime_error("invalid weight model name");
        }
        config.image_mesh.weight_model = weight_model_it->second;
    } else if (config.generator == GeneratorType::FILE) {
        const std::string filename = get_string_or_default("filename");
        if (filename.empty()) {
            throw std::runtime_error("missing filename");
        }
        config.input_graph.filename = filename;

        const auto        input_distributions = GetGraphDistributionMap();
        const std::string distribution_name =
            get_string_or_default("distribution", StringifyEnum(config.input_graph.distribution));
        const auto distribution_it = input_distributions.find(distribution_name);
        if (distribution_it == input_distributions.end()) {
            throw std::runtime_error("invalid graph distribution");
        }
        config.input_graph.distribution = distribution_it->second;

        config.input_graph.explicit_distribution_filename = get_string_or_default("explicit_distribution");
        config.input_graph.explicit_distribution_is_prefix_sum =
            get_bool_or_default("explicit_distribution_is_prefix_sum");

        const auto        formats     = GetInputFormatMap();
        const std::string format_name = get_string_or_default("input_format", StringifyEnum(config.input_graph.format));
        const auto        format_it   = formats.find(format_name);
        if (format_it == formats.end()) {
            throw std::runtime_error("invalid graph input format");
        }
        config.input_graph.format       = format_it->second;
        const auto edges                = get_string_or_default("hyperedge_distribution", "balance-edges");
        const auto vertices             = get_string_or_default("hypervertex_distribution", "balance-vertices");
        const auto edge_distributions   = GetHypergraphEdgeDistributionMap();
        const auto vertex_distributions = GetHypergraphVertexDistributionMap();
        if (!edge_distributions.count(edges) || !vertex_distributions.count(vertices)) {
            throw std::invalid_argument("invalid hypergraph input distribution");
        }
        config.input_graph.hyperedge_distribution   = edge_distributions.at(edges);
        config.input_graph.hypervertex_distribution = vertex_distributions.at(vertices);
    }
    {
        const auto        distributions = GetGraphRedistributionMap();
        const std::string distribution_name =
            get_string_or_default("redistribution", StringifyEnum(config.redistribution));
        const auto distribution_it = distributions.find(distribution_name);
        if (distribution_it == distributions.end()) {
            throw std::runtime_error("invalid graph distribution");
        }
        config.redistribution = distribution_it->second;
    }
    {
        const auto        models     = GetHypergraphModelMap();
        const std::string model_name = get_string_or_default("hypergraph_model", StringifyEnum(config.hypergraph_model));
        const auto        model_it   = models.find(model_name);
        if (model_it == models.end()) {
            throw std::runtime_error("invalid hypergraph model");
        }
        config.hypergraph_model = model_it->second;

        const auto        net_weights      = GetHypergraphNetWeightsMap();
        const std::string net_weights_name =
            get_string_or_default("hypergraph_net_weights", StringifyEnum(config.hypergraph_net_weights));
        const auto net_weights_it = net_weights.find(net_weights_name);
        if (net_weights_it == net_weights.end()) {
            throw std::runtime_error("invalid hypergraph net weights");
        }
        config.hypergraph_net_weights = net_weights_it->second;
    }

    {
        // edge weight generation
        const std::string edge_weight_generator_name =
            get_string_or_default("edgeweights_generator", StringifyEnum(config.edge_weights.generator_type));

        const auto edge_weight_generators   = GetEdgeWeightGeneratorTypeMap();
        const auto edge_weight_generator_it = edge_weight_generators.find(edge_weight_generator_name);
        if (edge_weight_generator_it == edge_weight_generators.end()) {
            throw std::runtime_error("invalid edge weight generator type");
        }
        config.edge_weights.generator_type = edge_weight_generator_it->second;
        config.edge_weights.weight_range_begin =
            get_sint_or_default("edgeweights_range_begin", config.edge_weights.weight_range_begin);
        config.edge_weights.weight_range_end =
            get_sint_or_default("edgeweights_range_end", config.edge_weights.weight_range_end);
    }
    {
        // vertex weight generation
        const std::string vertex_weight_generator_name =
            get_string_or_default("vertexweights_generator", StringifyEnum(config.vertex_weights.generator_type));

        const auto vertex_weight_generators   = GetVertexWeightGeneratorTypeMap();
        const auto vertex_weight_generator_it = vertex_weight_generators.find(vertex_weight_generator_name);
        if (vertex_weight_generator_it == vertex_weight_generators.end()) {
            throw std::runtime_error("invalid vertex weight generator type");
        }
        config.vertex_weights.generator_type = vertex_weight_generator_it->second;
        config.vertex_weights.weight_range_begin =
            get_sint_or_default("vertexweights_range_begin", config.vertex_weights.weight_range_begin);
        config.vertex_weights.weight_range_end =
            get_sint_or_default("vertexweights_range_end", config.vertex_weights.weight_range_end);
    }

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == ROOT && !option_keys.empty()) {
        std::stringstream sstr;
        sstr << "WARNING: unused options: ";
        for (const auto& key: option_keys) {
            sstr << key << " ";
        }
        sstr << "\n";
        std::cout << sstr.str();
    }

    if (config.is_hypergraph) {
        if (config.permute) {
            throw std::runtime_error("vertex permutation is not implemented for hypergraphs yet");
        }

        if (config.edge_weights.generator_type == EdgeWeightGeneratorType::EUCLIDEAN_DISTANCE) {
            throw std::runtime_error("euclidean distance edge weights are not supported for hypergraphs");
        }
    }

    if (config.is_hypergraph || config.hypergraph_model != HypergraphModel::NONE) {
        if (!config.output_graph.formats_explicit && config.output_graph.formats.size() == 1
            && config.output_graph.formats.front() == FileFormat::EDGE_LIST) {
            config.output_graph.formats = {FileFormat::HMETIS};
        }
    }

    return config;
}
} // namespace kagen
