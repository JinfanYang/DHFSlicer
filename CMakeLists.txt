cmake_minimum_required(VERSION 3.1)
project(slicingfab)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake)
set(BOOST_ROOT  ${CMAKE_CURRENT_SOURCE_DIR}/ext/boost_1_69_0)
set(Boost_USE_MULTITHREADED ON)

set(GCO_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/ext/GCO)
set(PACKING_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/ext/packing)
set(SLICING_REGISTRATION_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/libs/slicing_registration/)
set(FORCED_MILLING_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/libs/milling_deformation/)
set(EIGEN_ROOT  ${CMAKE_CURRENT_SOURCE_DIR}/ext/libigl/external/eigen)

## Flags required to build with visual studio
if( WIN32 )
  add_definitions( -D_SCL_SECURE_NO_DEPRECATE )
  add_definitions("-D_SCL_SECURE_NO_WARNINGS")
  add_definitions("-D_CRT_SECURE_NO_WARNINGS")
  add_definitions( /bigobj )
  add_definitions( /MP8 )
endif()

## Libigl options
option(LIBIGL_USE_STATIC_LIBRARY     "Use libigl as static library"    ON)
option(LIBIGL_WITH_OPENGL            "Use OpenGL"                      OFF)
option(LIBIGL_WITH_OPENGL_GLFW       "Use GLFW"                        OFF)
option(LIBIGL_WITH_CGAL              "Use CGAL"                        ON)
option(LIBIGL_WITH_EMBREE            "Use Embree"                      ON)
option(LIBIGL_WITH_TRIANGLE          "Use Triangle"                    ON)

find_package(LIBIGL REQUIRED QUIET)
find_package(OpenMP REQUIRED)

#GUROBI
find_package(GUROBI REQUIRED)
if (NOT GUROBI_FOUND)
  message(FATAL_ERROR "Could not find GUROBI solver.")
endif()
include_directories(${GUROBI_INCLUDE_DIR})

## Add graph cut
add_subdirectory( ${GCO_ROOT} )

## Forced milling lib
add_subdirectory(${FORCED_MILLING_ROOT})

## Slicing registration lib
add_subdirectory(${SLICING_REGISTRATION_ROOT})

file(GLOB SRCFILES src/*.cpp src/*.h)

message(info HERE ${FORCED_MILLING_INCLUDES})

add_executable( ${PROJECT_NAME} ${SRCFILES} )
target_include_directories( ${PROJECT_NAME} PUBLIC "${GCO_ROOT}" "${PACKING_ROOT}" "${SLICING_REGISTRATION_INCLUDE}" "${FORCED_MILLING_INCLUDES}")
target_link_libraries( ${PROJECT_NAME} igl::core igl::cgal igl::embree igl::triangle graph_cut slicing_registration_lib forced_milling_lib ${GUROBI_LIBRARY} OpenMP::OpenMP_CXX)
igl_copy_cgal_dll(${PROJECT_NAME})
