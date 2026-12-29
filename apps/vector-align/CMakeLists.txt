cmake_minimum_required(VERSION 3.16)
project(vector-align LANGUAGES C)
include(CTest)
find_package(curupixa CONFIG REQUIRED)
add_executable(vector-align main.c)
target_compile_features(vector-align PRIVATE c_std_17)
target_link_libraries(vector-align PRIVATE curupixa::core)
install(TARGETS vector-align RUNTIME DESTINATION bin)

if(BUILD_TESTING)
  add_test(NAME vector-align COMMAND ${CMAKE_COMMAND}
    -Dtool=$<TARGET_FILE:vector-align> -P ${CMAKE_CURRENT_SOURCE_DIR}/test.cmake)
endif()
