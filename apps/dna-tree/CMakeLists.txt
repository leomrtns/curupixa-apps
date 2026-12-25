cmake_minimum_required(VERSION 3.16)
project(dna-tree LANGUAGES C)
include(CTest)
find_package(curupixa CONFIG REQUIRED)
add_executable(dna-tree main.c)
target_compile_features(dna-tree PRIVATE c_std_17)
target_link_libraries(dna-tree PRIVATE curupixa::phylogenetics)
install(TARGETS dna-tree RUNTIME DESTINATION bin)

if(BUILD_TESTING)
  add_test(NAME dna-tree COMMAND ${CMAKE_COMMAND}
    -Dtool=$<TARGET_FILE:dna-tree> -P ${CMAKE_CURRENT_SOURCE_DIR}/test.cmake)
endif()
