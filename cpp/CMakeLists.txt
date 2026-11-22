cmake_minimum_required(VERSION 3.20)
project(projectmir_rectangles VERSION 0.2.0 LANGUAGES CXX)

include(GNUInstallDirs)

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

option(PROJECTMIR_BUILD_PYTHON "Build the pybind11 Python module" ON)
option(PROJECTMIR_BUILD_TESTS "Build native tests" ON)
option(PROJECTMIR_INSTALL_CPP "Install the C++ library, headers, and CMake package" ON)

find_package(Boost 1.70 REQUIRED)

add_library(projectmir_rectangles STATIC
    src/geometry.cpp
    src/paper_structures.cpp
    src/maintained_solver.cpp
    src/largest_rectangle.cpp)
add_library(projectmir::rectangles ALIAS projectmir_rectangles)
set_target_properties(projectmir_rectangles PROPERTIES
    EXPORT_NAME rectangles
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON)
target_include_directories(projectmir_rectangles PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(projectmir_rectangles PUBLIC Boost::headers)
target_compile_features(projectmir_rectangles PUBLIC cxx_std_17)
if(MSVC)
  target_compile_options(projectmir_rectangles PRIVATE /W4 /permissive-)
else()
  target_compile_options(projectmir_rectangles PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(PROJECTMIR_INSTALL_CPP)
  include(CMakePackageConfigHelpers)
  install(TARGETS projectmir_rectangles
      EXPORT ProjectMIRTargets
      ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
      LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
      RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
      INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  configure_package_config_file(
      cmake/ProjectMIRConfig.cmake.in
      ${CMAKE_CURRENT_BINARY_DIR}/ProjectMIRConfig.cmake
      INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ProjectMIR)
  write_basic_package_version_file(
      ${CMAKE_CURRENT_BINARY_DIR}/ProjectMIRConfigVersion.cmake
      VERSION ${PROJECT_VERSION}
      COMPATIBILITY SameMajorVersion)
  install(EXPORT ProjectMIRTargets
      FILE ProjectMIRTargets.cmake
      NAMESPACE projectmir::
      DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ProjectMIR)
  install(FILES
      ${CMAKE_CURRENT_BINARY_DIR}/ProjectMIRConfig.cmake
      ${CMAKE_CURRENT_BINARY_DIR}/ProjectMIRConfigVersion.cmake
      DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ProjectMIR)
endif()

if(PROJECTMIR_BUILD_PYTHON)
  find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
    OUTPUT_VARIABLE pybind11_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(_rectangles src/python_bindings.cpp)
  target_link_libraries(_rectangles PRIVATE projectmir_rectangles)
  if(MINGW)
    # Make the extension portable to Python processes that do not inherit the
    # MSYS2 runtime DLL search directory.
    target_link_options(_rectangles PRIVATE -static -static-libgcc -static-libstdc++)
  endif()
  install(TARGETS _rectangles LIBRARY DESTINATION projectmir RUNTIME DESTINATION projectmir)
endif()

if(PROJECTMIR_BUILD_TESTS)
  enable_testing()
  # Private, executable integration trace; not an installed solver API.
  add_executable(projectmir_moving_staircase_trace examples/moving_staircase_trace.cpp)
  target_link_libraries(projectmir_moving_staircase_trace PRIVATE projectmir_rectangles)
  foreach(suite IN ITEMS rectangles input_validation event_angle event_geometry event_equations event_engine exact_staircase exact_event_catalogue exact_topology_sweep exact_b1_contacts exact_b1_optimization exact_rectangle algebraic_candidates event_b1_contacts moving_staircase_state interior_step_events endpoint_step_events endpoint_geometry endpoint_vertex_events endpoint_split_events endpoint_event_index source_ray_events ray_step_events left_ray_step_events continuous_ray_events event_germ ray_tip_events two_foot_ray_events exact_visibility common_visibility autonomous_staircase_sweep maintained_b1 maintained_b2 exact_b3 paper_generators)
    add_executable(projectmir_test_${suite} tests/test_${suite}.cpp)
    target_link_libraries(projectmir_test_${suite} PRIVATE projectmir_rectangles)
    # Test assertions must remain active even when the library is optimized.
    if(MSVC)
      target_compile_options(projectmir_test_${suite} PRIVATE /UNDEBUG)
    else()
      target_compile_options(projectmir_test_${suite} PRIVATE -UNDEBUG)
    endif()
    add_test(NAME projectmir_${suite} COMMAND projectmir_test_${suite})
  endforeach()
  add_executable(projectmir_test_maintained_solver tests/test_maintained_solver.cpp)
  target_link_libraries(projectmir_test_maintained_solver PRIVATE projectmir_rectangles)
  add_test(NAME projectmir_maintained_solver COMMAND projectmir_test_maintained_solver)
  add_executable(projectmir_test_candidate_coverage tests/test_candidate_coverage.cpp)
  target_link_libraries(projectmir_test_candidate_coverage PRIVATE projectmir_rectangles)
  add_test(NAME projectmir_candidate_coverage COMMAND projectmir_test_candidate_coverage)
endif()
