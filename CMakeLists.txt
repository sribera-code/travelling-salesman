# Optionnel : le projet se compile aussi directement via scripts/build.ps1.
cmake_minimum_required(VERSION 3.16)
project(travelling_salesman CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(tsp src/main.cpp)

if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/codingame/solution.cpp)
    add_executable(solution codingame/solution.cpp)
endif()
