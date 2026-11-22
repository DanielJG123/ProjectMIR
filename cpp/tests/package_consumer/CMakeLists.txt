cmake_minimum_required(VERSION 3.20)
project(projectmir_package_consumer LANGUAGES CXX)

find_package(ProjectMIR CONFIG REQUIRED)

add_executable(projectmir_package_consumer main.cpp)
target_link_libraries(projectmir_package_consumer PRIVATE projectmir::rectangles)
