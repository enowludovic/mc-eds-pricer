cmake_minimum_required(VERSION 3.16)
project(mc_eds_pricer)

set(CMAKE_CXX_STANDARD 17)

# --- Ton executable principal ---
add_executable(main src/main.cpp)
target_include_directories(main PRIVATE include)

# --- Tes tests (Catch2 v2 header-only) ---
add_executable(tests tests/test_schema_eds.cpp)
target_include_directories(tests PRIVATE include)