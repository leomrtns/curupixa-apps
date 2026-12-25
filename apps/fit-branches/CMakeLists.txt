cmake_minimum_required(VERSION 3.16)
project(fit-branches LANGUAGES C)
include(CTest)
find_package(curupixa CONFIG REQUIRED)
add_executable(fit-branches main.c fit.c)
target_compile_features(fit-branches PRIVATE c_std_17)
target_link_libraries(fit-branches PRIVATE curupixa::phylogenetics)
install(TARGETS fit-branches RUNTIME DESTINATION bin)

if(BUILD_TESTING)
  add_test(NAME fit-branches COMMAND ${CMAKE_COMMAND}
    -Dtool=$<TARGET_FILE:fit-branches> -P ${CMAKE_CURRENT_SOURCE_DIR}/test.cmake)
endif()
