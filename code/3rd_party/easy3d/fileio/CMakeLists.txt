cmake_minimum_required(VERSION 3.12)

get_filename_component(MODULE_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
set(PROJECT_NAME easy3d_${MODULE_NAME})
project(${PROJECT_NAME})


set(${PROJECT_NAME}_HEADERS
    graph_io.h
    ply_reader_writer.h
    point_cloud_io.h
    surface_mesh_io.h
    )

set(${PROJECT_NAME}_SOURCES
    graph_io.cpp
    graph_io_ply.cpp
    ply_reader_writer.cpp
    point_cloud_io.cpp
    point_cloud_io_xyz.cpp
    surface_mesh_io.cpp
    surface_mesh_io_obj.cpp
    )


add_library(${PROJECT_NAME} STATIC ${${PROJECT_NAME}_SOURCES} ${${PROJECT_NAME}_HEADERS} )

set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "3rd_party/easy3d")

target_include_directories(${PROJECT_NAME} PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})

target_link_libraries(${PROJECT_NAME} PUBLIC easy3d_core easy3d_util 3rd_rply)

if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
endif ()
