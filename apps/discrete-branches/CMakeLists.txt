cmake_minimum_required(VERSION 3.16)
project(discrete-branches LANGUAGES C)
include(CTest)
find_package(curupixa CONFIG REQUIRED)
add_executable(discrete-branches main.c fit.c search.c)
target_compile_features(discrete-branches PRIVATE c_std_17)
target_link_libraries(discrete-branches PRIVATE curupixa::phylogenetics)
install(TARGETS discrete-branches RUNTIME DESTINATION bin)

if(BUILD_TESTING)
  add_test(NAME discrete-branches COMMAND ${CMAKE_COMMAND}
    -Dtool=$<TARGET_FILE:discrete-branches> -P ${CMAKE_CURRENT_SOURCE_DIR}/test.cmake)
endif()
