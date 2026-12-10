get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})


set(method_HEADERS
        face_selection.h
        hypothesis_generator.h
        method_common.h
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


add_library(${PROJECT_NAME} SHARED ${method_SOURCES} ${method_HEADERS})
set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "PolyFit")

target_include_directories(${PROJECT_NAME} PUBLIC ${POLYFIT_INCLUDE_DIR})


target_compile_definitions(${PROJECT_NAME} PRIVATE METHOD_EXPORTS)


if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE
            _CRT_SECURE_NO_WARNINGS
            _CRT_SECURE_NO_DEPRECATE
            )
endif ()

# The base class Model (of PointCloud and SurfaceMesh) is implemented in the viewer part of
# Easy3D. The alpha shape of a face and the kd-tree search are in 3rd_easy3d too
# (easy3d/algo/alpha_shape_mesh.h and easy3d/algo/kdtree_search.h).
# PRIVATE: the libraries are linked into libmethod, the users of libmethod link what they
# use themselves. PUBLIC would put the static library on the link line of every user twice,
# and the linker warns about the duplicate archive.
# 3rd_easy3d brings its own dependencies (rply, triangle, glew, glfw) along.
target_link_libraries(${PROJECT_NAME} PRIVATE 3rd_easy3d solver)

# RPATH settings for macOS and Linux
if (APPLE)
    # For macOS, @loader_path ensures the library looks for dependencies relative to the location of the module.
    set_target_properties(${PROJECT_NAME} PROPERTIES
            BUILD_RPATH "@loader_path"
            INSTALL_RPATH "@loader_path"
            )
elseif (UNIX)
    # For Linux, $ORIGIN ensures the library looks for dependencies relative to the location of the module.
    set_target_properties(${PROJECT_NAME} PROPERTIES
            BUILD_RPATH "$ORIGIN"
            INSTALL_RPATH "$ORIGIN"
            )
endif ()
