cmake_minimum_required(VERSION 3.16)
project(curupixa-apps LANGUAGES C)
include(CTest)

# Each subdirectory also works as an independent source distribution.
add_subdirectory(apps/dna-tree)
add_subdirectory(apps/discrete-branches)
add_subdirectory(apps/vector-align)
