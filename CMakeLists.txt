cmake_minimum_required(VERSION 3.22)
project(qwqdsp)

# deps using marcos
# QWQDSP_HAVE_IPP (need cmake ipp target)
# QWQDSP_HAVE_ACCELERATE (-framework Accelerate)

# deps using cmake vars
# QWQDSP_USE_EIGEN  — need cmake eigen target
# QWQDSP_USE_RAYLIB — need cmake raylib target
# QWQDSP_BUILD_TESTS
# QWQDSP_USE_MATPLOT

# main library
add_library(qwqdsp INTERFACE)
target_include_directories(qwqdsp INTERFACE "include")
target_compile_features(qwqdsp INTERFACE cxx_std_20)

function(qwqdsp_add_pffft)
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/libs/pffft/CMakeLists.txt")
        message(FATAL_ERROR "PFFFT is missing. Run git submodule update --init libs/pffft from the qwqdsp repository.")
    endif()

    set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
    set(PFFFT_USE_TYPE_FLOAT ON)
    set(PFFFT_USE_TYPE_DOUBLE OFF)
    set(PFFFT_BUILD_TESTS OFF)
    set(PFFFT_BUILD_BENCHMARKS OFF)
    set(PFFFT_BUILD_EXAMPLES OFF)
    set(INSTALL_PFFFT OFF)
    add_subdirectory(libs/pffft EXCLUDE_FROM_ALL)
endfunction()

if(NOT TARGET PFFFT::PFFFT)
    qwqdsp_add_pffft()
endif()

target_link_libraries(qwqdsp INTERFACE PFFFT::PFFFT)

if(QWQDSP_USE_EIGEN)
    target_compile_definitions(qwqdsp INTERFACE QWQDSP_HAVE_EIGEN)
endif()

if(QWQDSP_USE_SIMDE)
    target_compile_definitions(qwqdsp PUBLIC QWQDSP_HAVE_SIMDE)
endif()

if(QWQDSP_BUILD_TESTS)
    set(QWQDSP_SRC_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
    include(cmake/qwqdsp_targets.cmake)

    enable_testing()

    add_subdirectory(support)
    add_subdirectory(tests)
    add_subdirectory(example)
    add_subdirectory(labs)
endif()
