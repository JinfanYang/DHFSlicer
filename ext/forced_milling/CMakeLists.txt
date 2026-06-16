cmake_minimum_required(VERSION 3.9)

project(forced_milling)

include_directories(${EIGEN_ROOT})

#GUROBI
find_package(GUROBI REQUIRED)
if (NOT GUROBI_FOUND)
  message(FATAL_ERROR "Could not find GUROBI solver.")
endif()

include_directories(${GUROBI_INCLUDE_DIR})
message(STATUS "GUROBI_INCLUDE_DIR => ${GUROBI_INCLUDE_DIR}")
message(STATUS "GUROBI_LIBRARY     => ${GUROBI_LIBRARY}")

file(GLOB_RECURSE SRC_FILES *.cpp *.h
                            ./debug_utils/*.cpp ./debug_utils/*.h)

# make visual studio mirror the project structure from disc inside the IDE
# (this must be done before the target definition)
set_property(GLOBAL PROPERTY USE_FOLDERS ON)
MACRO(SOURCE_GROUP_BY_FOLDER FILELIST)
  SET(SOURCE_GROUP_DELIMITER "/")
  SET(last_dir "")
  SET(files "")

  FOREACH(file ${ARGV})
    file(RELATIVE_PATH relative_file "${PROJECT_SOURCE_DIR}/${target}" ${file})

    GET_FILENAME_COMPONENT(dir "${relative_file}" PATH)
    
    IF (NOT "${dir}" STREQUAL "${last_dir}")
      IF (files)
        SOURCE_GROUP("${last_dir}" FILES ${files})
      ENDIF (files)
      SET(files "")
    ENDIF (NOT "${dir}" STREQUAL "${last_dir}")
    SET(files ${files} ${file})
    SET(last_dir "${dir}")
  ENDFOREACH(file)

  IF (files)
    SOURCE_GROUP("${last_dir}" FILES ${files})
  ENDIF (files)
ENDMACRO(SOURCE_GROUP_BY_FOLDER)

SOURCE_GROUP_BY_FOLDER(${SRC_FILES})

add_library(forced_milling STATIC ${SRC_FILES})

target_link_libraries(forced_milling ${GUROBI_LIBRARIES})
