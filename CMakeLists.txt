cmake_minimum_required(VERSION 3.20)

set(CMAKE_CXX_COMPILER "$ENV{INSTALL_BIN_DIR}/ompi/bin/mpicxx")

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)


cmake_path(GET CMAKE_CURRENT_SOURCE_DIR FILENAME DIR_NAME)

message("STARTING COMPILING")

message("The project name is ${DIR_NAME}")

set(PROJECT ${DIR_NAME})

find_package(MFEM REQUIRED)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${PROJECT}/lib)

set(SOURCE_DIRECTORY "src/")
set(HEADER_DIRECTORY "header/")

project(${PROJECT})

add_executable(${PROJECT} ${SOURCE_DIRECTORY}/main.cpp)

target_sources(${PROJECT} PRIVATE ${SOURCE_DIRECTORY}/main.cpp)
target_link_libraries(${PROJECT} ${MFEM_LIBRARIES})