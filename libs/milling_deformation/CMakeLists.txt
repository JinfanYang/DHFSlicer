cmake_minimum_required(VERSION 3.9)
project(forced_milling_lib)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake)
set(FORCED_MILLING_INCLUDES ${CMAKE_CURRENT_SOURCE_DIR}/src/ CACHE STRING "Include directory for the forced_milling lib")

message(info HERE ${EIGEN_ROOT})
include_directories(${EIGEN_ROOT})

#GUROBI
find_package(GUROBI REQUIRED)
if (NOT GUROBI_FOUND)
  message(FATAL_ERROR "Could not find GUROBI solver.")
endif()

include_directories(${GUROBI_INCLUDE_DIR})
message(STATUS "GUROBI_INCLUDE_DIR => ${GUROBI_INCLUDE_DIR}")
message(STATUS "GUROBI_LIBRARY     => ${GUROBI_LIBRARY}")
message(STATUS "GUROBI_LIB_NAME    => ${GUROBI_LIB_NAME}")

file(GLOB_RECURSE SRC_FILES ./src/*.cpp ./src/*.h
                            .src/debug_utils/*.cpp .src/debug_utils/*.h)

# make visual studio mirror the project structure from disc inside the IDE
# (this must be done before the target definition)
include(folder_structure)
SOURCE_GROUP_BY_FOLDER(${SRC_FILES})

include(mvs_fix_runtime)
FORCE_CORRECT_VS_C_RUNTIME()

add_library(forced_milling_lib STATIC ${SRC_FILES})
target_link_libraries(forced_milling_lib ${GUROBI_LIBRARIES})
