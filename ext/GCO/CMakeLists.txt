cmake_minimum_required(VERSION 3.1)
project(graph_cut)

file(GLOB GCOSRCFILES graph_cut/*.cpp graph_cut/*.h)

add_library(graph_cut STATIC ${GCOSRCFILES})
