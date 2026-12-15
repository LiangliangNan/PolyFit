get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})


set(method_HEADERS
        face_selection.h
        hypothesis_generator.h
        method_global.h
        polygonalizer.h
        reconstruction.h
        )

set(method_SOURCES
        face_selection.cpp
        hypothesis_generator.cpp
        method_global.cpp
        polygonalizer.cpp
        reconstruction.cpp
        )


add_library(${PROJECT_NAME} STATIC ${method_SOURCES} ${method_HEADERS})
set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "PolyFit")

target_include_directories(${PROJECT_NAME} PUBLIC ${POLYFIT_INCLUDE_DIR})


if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE
            _CRT_SECURE_NO_WARNINGS
            _CRT_SECURE_NO_DEPRECATE
            )
endif ()

# The base class Model (of PointCloud and SurfaceMesh) is implemented in the viewer part of
# Easy3D. The alpha shape of a face and the kd-tree search are in 3rd_easy3d too
# (easy3d/algo/alpha_shape_mesh.h and easy3d/algo/kdtree_search.h).
# The libraries are static, so the users link them and their dependencies.
# PUBLIC: the method headers use Easy3D types and solver types, so the users get the include
# directories and the link dependencies.
# 3rd_easy3d brings its own dependencies (rply, triangle, glew, glfw) along.
target_link_libraries(${PROJECT_NAME} PUBLIC 3rd_easy3d solver)
