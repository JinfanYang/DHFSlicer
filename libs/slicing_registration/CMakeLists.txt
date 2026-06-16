# Export variables to the parent project:
#    SLICING_REGISTRATION_INCLUDE

cmake_minimum_required(VERSION 3.9)
project(slicing_registration_lib)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake)
set(SLICING_REGISTRATION_INCLUDE ${CMAKE_CURRENT_SOURCE_DIR}/include/ CACHE STRING "Include directory for the slicing_registration lib")
set(VCG_LIB_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/ext/vcg)

include_directories(${EIGEN_ROOT})
include_directories(${VCG_LIB_ROOT})

find_package(LIBIGL REQUIRED QUIET)

file(GLOB_RECURSE SRC_FILES ./src/*.cpp ./src/*.h
                            ./src/debug_utils/*.cpp ./src/debug_utils/*.h)

# make visual studio mirror the project structure from disc inside the IDE
# (this must be done before the target definition)
include(folder_structure)
SOURCE_GROUP_BY_FOLDER(${SRC_FILES})

include(mvs_fix_runtime)
FORCE_CORRECT_VS_C_RUNTIME()

add_library(slicing_registration_lib STATIC ${SRC_FILES})
target_link_libraries(slicing_registration_lib igl::core igl::embree)
