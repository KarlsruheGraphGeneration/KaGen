################################################################################
# include/CMakeLists.txt
#
# CMake file for generator library
#
# Copyright (C) 2017 Sebastian Lamm <lamm@kit.edu>
#
# All rights reserved. Published under the BSD-2 license in the LICENSE file.
################################################################################

file(GLOB_RECURSE KAGEN_SOURCE_FILES CONFIGURE_DEPENDS 
	*.cpp *.h *.hpp)

# If we do not have CGal, exclude Delaunay generators 
if (NOT CGAL_FOUND)
    list(FILTER KAGEN_SOURCE_FILES EXCLUDE REGEX "delaunay.*")
endif ()

# If we do not have MKL, exclude MKL headers
if (NOT MKL_FOUND)
    list(FILTER KAGEN_SOURCE_FILES EXCLUDE REGEX "mkl.*")
endif ()

option(
    KAGEN_ENABLE_HYPER_INSTRUMENTATION
    "Enable hypergraph generator instrumentation"
    OFF
)

option(
    KAGEN_ENABLE_HIERARCHICAL_CELLS
    "Enable hierarchical traversal of geometric cells"
    OFF
)

option(
    KAGEN_ENABLE_PEAK_RSS
    "Report the peak resident set size (max/avg over PEs) after in-memory generation"
    OFF
)

option(
    KAGEN_USE_LOGBINOM_CURSOR_CACHE
    "Use cursor recurrence for LogBinomCache::Get"
    OFF
)

add_library(KaGen ${KAGEN_SOURCE_FILES})

# Definitions that change class layouts in headers must be PUBLIC, so that
# consumers including those headers agree with the library on object layouts.
target_compile_definitions(KaGen
    PRIVATE
        $<$<BOOL:${KAGEN_ENABLE_PEAK_RSS}>:KAGEN_ENABLE_PEAK_RSS>

    PUBLIC
        $<$<BOOL:${KAGEN_ENABLE_HYPER_INSTRUMENTATION}>:KAGEN_ENABLE_HYPER_INSTRUMENTATION>
        $<$<BOOL:${KAGEN_USE_LOGBINOM_CURSOR_CACHE}>:KAGEN_USE_LOGBINOM_CURSOR_CACHE>
        $<$<BOOL:${KAGEN_ENABLE_HIERARCHICAL_CELLS}>:KAGEN_ENABLE_HIERARCHICAL_CELLS>
)
target_compile_features(KaGen PRIVATE cxx_std_17)
target_link_libraries(KaGen PUBLIC ${KAGEN_LINK_LIBRARIES})
target_include_directories(KaGen PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>)
target_include_directories(KaGen PRIVATE ${KAGEN_INCLUDE_DIRS})
target_compile_options(KaGen PRIVATE ${KAGEN_WARNING_FLAGS})

# Allow library users to include kagen.h without kagen/ prefix
target_include_directories(KaGen INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)
