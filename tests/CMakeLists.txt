# Copy test data to build directory
file(COPY data DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Fetch googletest
if (KAGEN_USE_BUNDLED_GTEST)
    include(FetchContent)

    FetchContent_Declare(googletest
        SYSTEM
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG release-1.12.1
        EXCLUDE_FROM_ALL)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
else ()
    find_package(GTest REQUIRED)
endif ()

include(GoogleTest)
include(cmake/KaTestrophe.cmake)

function (kagen_add_test KAGEN_TARGET_NAME)
    cmake_parse_arguments("KAGEN"
        ""
        ""
        "FILES;CORES"
        ${ARGN})

    katestrophe_add_test_executable(${KAGEN_TARGET_NAME} FILES ${KAGEN_FILES})
    target_link_libraries(${KAGEN_TARGET_NAME} PRIVATE
        mpi-gtest-main
        KaGen::KaGen)
    target_include_directories(${KAGEN_TARGET_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    katestrophe_add_mpi_test(${KAGEN_TARGET_NAME} CORES ${KAGEN_CORES})
endfunction ()

###
### Add unit tests
###

# Grid Graph Generators
kagen_add_test(test_grid_parameters
    FILES grid/grid_parameters_test.cpp
    CORES 1)

# Path Graph Generator
kagen_add_test(test_path_generator
    FILES path/general_path_generator_test.cpp
    CORES 1 2 3 4 8 16)

# Image Mesh Generator
kagen_add_test(test_kargb 
    FILES image/kargb_test.cpp 
    CORES 1)

# File Graph Generator
kagen_add_test(test_generic_file_generator
    FILES file/generic_file_generator_test.cpp
    CORES 1 2 3 4 8 16)

kagen_add_test(test_parhip_reader_writer
    FILES file/parhip_reader_writer.cpp
    CORES 1 2 3 4 8)


# Geometric Generator
kagen_add_test(test_rgg2d
        FILES geometric/rgg2d_test.cpp
        CORES 1 2 3 4 5 6)

kagen_add_test(test_rgg3d
        FILES geometric/rgg3d_test.cpp
        CORES 1 2 3 4 5 6)

kagen_add_test(test_hyperbolic
        FILES geometric/hyperbolic_test.cpp
        CORES 1 2 3 4 5 6)

kagen_add_test(test_edge_weights
        FILES edge_weights/edge_generation_test.cpp
        CORES 1 2 4)

kagen_add_test(test_permutation
        FILES permutation/permutation_test.cpp
        CORES 1 2 4)

kagen_add_test(test_edge_range
        FILES edge_range.cpp
        CORES 1)

kagen_add_test(test_find_pe_in_range
        FILES utils/find_pe_in_range_test.cpp
        CORES 1)

kagen_add_test(test_flat_hash_set
        FILES utils/flat_hash_set_test.cpp
        CORES 1)

kagen_add_test(test_big_integer
        FILES utils/big_integer_test.cpp
        CORES 1)

kagen_add_test(test_beta_sampling
        FILES utils/beta_sampling_test.cpp
        CORES 1)

kagen_add_test(test_redistribute_edges
        FILES postprocessor/redistribute_edges_test.cpp
        CORES 1 2 4)

kagen_add_test(test_rmat_distribution
        FILES rmat/rmat_distribution_test.cpp
        CORES 1 2 4)

kagen_add_test(test_rmat_scramble
        FILES rmat/rmat_scramble_test.cpp
        CORES 1 2 3 4)

# Hypergraph Generator
kagen_add_test(test_option_string_result
    FILES hypergraph/option_string_result_test.cpp
    CORES 1 2)

kagen_add_test(test_hmetis_reader_writer
    FILES file/hmetis_reader_writer_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_io_compatibility
    FILES file/io_compatibility_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_graph_to_hypergraph
    FILES hypergraph/graph_to_hypergraph_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_hypergraph_options
    FILES hypergraph/option_string_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_hypergraph_validator
    FILES hypergraph/validator_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_hybrid_counts
    FILES hypergraph/hybrid_counts_test.cpp
    CORES 1 2 4)

kagen_add_test(test_hgnm
    FILES hypergraph/hgnm_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_hgnp
    FILES hypergraph/hgnp_test.cpp
    CORES 1 2 3 4)

kagen_add_test(test_hrgg2d
    FILES hypergraph/hrgg2d_test.cpp
    CORES 1 2 4)

kagen_add_test(test_hrhg
    FILES hypergraph/hrhg_test.cpp
    CORES 1 2 4)

kagen_add_test(test_hrgg2d_geometry
    FILES hypergraph/hrgg2d_geometry_test.cpp
    CORES 1)

kagen_add_test(test_hrhg_geometry
    FILES hypergraph/hrhg_geometry_test.cpp
    CORES 1)

kagen_add_test(test_cigam_rank_sampling
    FILES hypergraph/cigam_rank_sampling_test.cpp
    CORES 1)

kagen_add_test(test_cigam
    FILES hypergraph/cigam_test.cpp
    CORES 1 2 4)
