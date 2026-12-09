get_filename_component(module ${CMAKE_CURRENT_SOURCE_DIR} NAME)

# Jonathan Richard Shewchuk's 'triangle': a 2D Delaunay triangulation and the generation of
# triangular meshes. easy3d's Delaunay2 uses it.
add_library(3rd_${module} STATIC triangle.c triangle.h)
set_target_properties(3rd_${module} PROPERTIES
        FOLDER "3rd_party")
target_include_directories(3rd_${module} PUBLIC ${POLYFIT_CODE_DIR})
target_compile_definitions(3rd_${module} PRIVATE TRILIBRARY)
