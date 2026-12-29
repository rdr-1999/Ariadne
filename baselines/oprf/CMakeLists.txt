# The two simpler designs of the paper's Section 10.4 on the RR22 OPRF of volePSI. Build with the
# volePSI that ZC26 uses (baselines/zc26/README.md), installed to ../libvolepsi:
#   cmake -S baselines/oprf -B build-oprf -DCMAKE_BUILD_TYPE=Release -DvolePSI_DIR=/path/to/libvolepsi/lib/cmake/volePSI
#   cmake --build build-oprf --parallel
cmake_minimum_required(VERSION 3.15)
project(ariadne_baselines CXX)
find_package(volePSI REQUIRED)
add_executable(bench_baselines bench_baselines.cpp)
target_link_libraries(bench_baselines visa::volePSI)
target_compile_options(bench_baselines PRIVATE -O3 -march=native)
