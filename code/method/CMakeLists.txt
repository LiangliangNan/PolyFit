get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})


set(method_HEADERS
        face_selection.h
        hypothesis_generator.h
        method_common.h
        method_global.h
        plane_merger.h
        reconstruction.h
        )

set(method_SOURCES
        face_selection.cpp
        hypothesis_generator.cpp
        method_global.cpp
        plane_merger.cpp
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

# The base class Model (of PointCloud and SurfaceMesh) is implemented in easy3d_viewer.
# The alpha shape of a face and the kd-tree search are in easy3d_algo
# (easy3d/algo/alpha_shape_mesh.h and easy3d/algo/kdtree_search.h).
# PRIVATE: the libraries are linked into libmethod, the users of libmethod link what they
# use themselves. PUBLIC would put the static Easy3D libraries on the link line of every
# user twice, and the linker warns about the duplicate archives.
# easy3d_viewer and easy3d_algo bring easy3d_core and easy3d_util along.
target_link_libraries(${PROJECT_NAME} PRIVATE easy3d_viewer easy3d_algo solver)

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
