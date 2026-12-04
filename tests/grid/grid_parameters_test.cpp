#include "kagen/context.h"
#include "kagen/generators/generator.h"
#include "kagen/generators/grid/grid_2d.h"
#include "kagen/generators/grid/grid_3d.h"

#include <gtest/gtest.h>

#include <string>

using namespace kagen;

namespace {
// 32 x 32 grid: at most 2 * 32 * 31 = 1984 edges.
PGeneratorConfig Grid2DConfig(const SInt m) {
    PGeneratorConfig config;
    config.grid_x = 32;
    config.grid_y = 32;
    config.m      = m;
    return config;
}

// 8 x 8 x 16 grid: at most 3 * 1024 - 8 * 16 - 8 * 16 - 8 * 8 = 2752 edges.
PGeneratorConfig Grid3DConfig(const SInt m) {
    PGeneratorConfig config;
    config.grid_x = 8;
    config.grid_y = 8;
    config.grid_z = 16;
    config.m      = m;
    return config;
}

template <typename Factory>
void ExpectInfeasible(const PGeneratorConfig& config) {
    try {
        Factory().NormalizeParameters(config, 0, 1, false);
        FAIL() << "expected a ConfigurationError";
    } catch (const ConfigurationError& error) {
        EXPECT_EQ(std::string(error.what()), "Configuration infeasible, too many edges");
    }
}
} // namespace

// The library runs without output (quiet); infeasible edge counts must still be rejected, since edges are sampled
// with probability p = 2m / max_directed_edges, which is undefined for p > 1.
TEST(GridParametersTest, rejects_infeasible_edge_count_without_output) {
    ExpectInfeasible<Grid2DFactory>(Grid2DConfig(1985));
    ExpectInfeasible<Grid3DFactory>(Grid3DConfig(2753));
}

TEST(GridParametersTest, accepts_feasible_edge_count_without_output) {
    const auto config_2d = Grid2DFactory().NormalizeParameters(Grid2DConfig(1984), 0, 1, false);
    EXPECT_DOUBLE_EQ(config_2d.p, 1.0);
    const auto config_3d = Grid3DFactory().NormalizeParameters(Grid3DConfig(2752), 0, 1, false);
    EXPECT_DOUBLE_EQ(config_3d.p, 1.0);
}
