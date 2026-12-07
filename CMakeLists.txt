cmake_minimum_required(VERSION 3.22)
project(qwqdsp)

# 依赖由宏控制，外部链接
# QWQDSP_HAVE_IPP (需外部链接ipp)
# QWQDSP_HAVE_ACCELERATE (-framework Accelerate)

# 依赖由外部 CMake 控制:
# QWQDSP_USE_EIGEN  — 定义QWQDSP_HAVE_EIGEN  (需外部链接 qwqdsp_eigen)
# QWQDSP_USE_SIMDE  — 定义QWQDSP_HAVE_SIMDE  (需外部链接 simde)
# QWQDSP_USE_RAYLIB — playing 和 GUI测试 依赖 (需外部提供 raylib)
# QWQDSP_BUILD_TESTS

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

# 仅定义编译宏 — 链接由外部 CMake 负责
if(QWQDSP_USE_EIGEN)
    target_compile_definitions(qwqdsp INTERFACE QWQDSP_HAVE_EIGEN)
endif()

if(QWQDSP_USE_SIMDE)
    target_compile_definitions(qwqdsp PUBLIC QWQDSP_HAVE_SIMDE)
endif()

# enable tests / examples / labs
if(QWQDSP_BUILD_TESTS)
    set(QWQDSP_SRC_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
    include(cmake/qwqdsp_targets.cmake)

    # 测试用 CTest 跑：ctest --test-dir build -C Debug --output-on-failure
    enable_testing()

    add_subdirectory(support)
    add_subdirectory(tests)
    add_subdirectory(example)
    add_subdirectory(labs)
endif()
