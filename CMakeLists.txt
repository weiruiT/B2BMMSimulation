cmake_minimum_required(VERSION 3.16)
project(B2BMM_Simulation LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
find_package(Garfield REQUIRED)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
# Generate all C++ defaults from the same data-only file as the run scripts.
# A run may select its immutable configuration snapshot with -DB2B_DEFAULTS_FILE.
set(B2B_DEFAULTS_FILE "${CMAKE_CURRENT_SOURCE_DIR}/config/defaults.env" CACHE FILEPATH "B2BMM configuration defaults")
get_filename_component(B2B_DEFAULTS_FILE "${B2B_DEFAULTS_FILE}" ABSOLUTE BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  "${B2B_DEFAULTS_FILE}" "${CMAKE_CURRENT_SOURCE_DIR}/config/defaults.py")
set(B2B_GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
execute_process(
  COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/config/defaults.py"
    --config "${B2B_DEFAULTS_FILE}" --cpp "${B2B_GENERATED_DIR}/Defaults.hh"
  RESULT_VARIABLE B2B_CONFIG_RESULT)
if(NOT B2B_CONFIG_RESULT EQUAL 0)
  message(FATAL_ERROR "Cannot generate B2BMM defaults from ${B2B_DEFAULTS_FILE}")
endif()
foreach(app check_field single_electron heed_track gas_transport primary_heed muon_response sample_field)
  add_executable(${app} src/${app}.cc)
  target_link_libraries(${app} PRIVATE Garfield::Garfield)
  target_include_directories(${app} PRIVATE "${B2B_GENERATED_DIR}")
  target_compile_options(${app} PRIVATE -Wall -Wextra -Wpedantic)
endforeach()
enable_testing()
add_executable(test_transport tests/test_transport.cc)
target_link_libraries(test_transport PRIVATE Garfield::Garfield)
target_include_directories(test_transport PRIVATE "${B2B_GENERATED_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_options(test_transport PRIVATE -Wall -Wextra -Wpedantic)
add_test(NAME transport_observables COMMAND test_transport)
