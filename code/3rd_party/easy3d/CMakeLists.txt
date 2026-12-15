# Easy3D (the early copy in 3rd_party/easy3d) is built as one static library, 3rd_easy3d. The
# module folders of that copy are only a structure of the sources: every file needs the same
# include directory of the 'code' folder (the headers are included as <easy3d/...> and
# <3rd_party/...>), so one target is enough.
#
# Of the 'algo' module, only the 2D Delaunay triangulation, the alpha shape mesh built on it
# and the kd-tree search are built: the other algorithms need libraries that are not part of
# this copy.
#
# 'viewer/texture.cpp' is not built: it belongs to a later version of Easy3D and needs the
# private headers 'Texture_p.h' and 'Texturehelper_p.h', which are not in this copy.

set(EASY3D_DIR ${POLYFIT_3RD_PARTY_DIR}/easy3d)

# the data structures (point clouds, surface meshes, graphs, ...)
set(EASY3D_CORE_SOURCES
        ${EASY3D_DIR}/core/graph.cpp
        ${EASY3D_DIR}/core/point_cloud.cpp
        ${EASY3D_DIR}/core/surface_mesh.cpp
        )

# file system, strings, timers and the native dialogs
set(EASY3D_UTIL_SOURCES
        ${EASY3D_DIR}/util/chrono_watch.cpp
        ${EASY3D_DIR}/util/file_system.cpp
        ${EASY3D_DIR}/util/stop_watch.cpp
        ${EASY3D_DIR}/util/string.cpp
        )

# the readers and writers of point clouds, surface meshes and graphs
set(EASY3D_FILEIO_SOURCES
        ${EASY3D_DIR}/fileio/graph_io.cpp
        ${EASY3D_DIR}/fileio/graph_io_ply.cpp
        ${EASY3D_DIR}/fileio/image_io.cpp
        ${EASY3D_DIR}/fileio/ply_reader_writer.cpp
        ${EASY3D_DIR}/fileio/point_cloud_io.cpp
        ${EASY3D_DIR}/fileio/point_cloud_io_vg.cpp
        ${EASY3D_DIR}/fileio/point_cloud_io_xyz.cpp
        ${EASY3D_DIR}/fileio/surface_mesh_io.cpp
        ${EASY3D_DIR}/fileio/surface_mesh_io_obj.cpp
        ${EASY3D_DIR}/fileio/translator.cpp
        )

# the window, the camera, the shaders and the rendering
set(EASY3D_VIEWER_SOURCES
        ${EASY3D_DIR}/viewer/ambient_occlusion.cpp
        ${EASY3D_DIR}/viewer/average_color_blending.cpp
        ${EASY3D_DIR}/viewer/camera.cpp
        ${EASY3D_DIR}/viewer/constraint.cpp
        ${EASY3D_DIR}/viewer/drawable.cpp
        ${EASY3D_DIR}/viewer/dual_depth_peeling.cpp
        ${EASY3D_DIR}/viewer/eye_dome_lighting.cpp
        ${EASY3D_DIR}/viewer/frame.cpp
        ${EASY3D_DIR}/viewer/framebuffer_object.cpp
        ${EASY3D_DIR}/viewer/frustum.cpp
        ${EASY3D_DIR}/viewer/manipulated_camera_frame.cpp
        ${EASY3D_DIR}/viewer/manipulated_frame.cpp
        ${EASY3D_DIR}/viewer/model.cpp
        ${EASY3D_DIR}/viewer/opengl_error.cpp
        ${EASY3D_DIR}/viewer/opengl_info.cpp
        ${EASY3D_DIR}/viewer/opengl_timer.cpp
        ${EASY3D_DIR}/viewer/primitives.cpp
        ${EASY3D_DIR}/viewer/read_pixel.cpp
        ${EASY3D_DIR}/viewer/setting.cpp
        ${EASY3D_DIR}/viewer/shader_manager.cpp
        ${EASY3D_DIR}/viewer/shader_program.cpp
        ${EASY3D_DIR}/viewer/shadow.cpp
        ${EASY3D_DIR}/viewer/soft_shadow.cpp
        ${EASY3D_DIR}/viewer/transform.cpp
        ${EASY3D_DIR}/viewer/transform_decompose.cpp
        ${EASY3D_DIR}/viewer/vertex_array_object.cpp
        ${EASY3D_DIR}/viewer/viewer.cpp
        )

# the algorithms that this copy of the code uses
set(EASY3D_ALGO_SOURCES
        ${EASY3D_DIR}/algo/alpha_shape_mesh.cpp
        ${EASY3D_DIR}/algo/delaunay.cpp
        ${EASY3D_DIR}/algo/delaunay_2d.cpp
        ${EASY3D_DIR}/algo/kdtree/kdTree.cpp
        ${EASY3D_DIR}/algo/kdtree_search.cpp
        ${EASY3D_DIR}/algo/surface_mesh_stitching.cpp
        )

# The dialogs are implemented once per platform.
if (WIN32)
    list(APPEND EASY3D_UTIL_SOURCES ${EASY3D_DIR}/util/dialogs/dialogs_win32.cpp)
elseif (APPLE)
    list(APPEND EASY3D_UTIL_SOURCES ${EASY3D_DIR}/util/dialogs/dialogs_macos.cpp)
    # the macOS dialogs are written in Objective-C++
    set_source_files_properties(${EASY3D_DIR}/util/dialogs/dialogs_macos.cpp
            PROPERTIES COMPILE_FLAGS "-x objective-c++")
else ()
    list(APPEND EASY3D_UTIL_SOURCES ${EASY3D_DIR}/util/dialogs/dialogs_linux.cpp)
endif ()

add_library(3rd_easy3d STATIC
        ${EASY3D_CORE_SOURCES}
        ${EASY3D_UTIL_SOURCES}
        ${EASY3D_FILEIO_SOURCES}
        ${EASY3D_VIEWER_SOURCES}
        ${EASY3D_ALGO_SOURCES}
        )

# Hide the symbols of this static library: it is linked into several shared libraries and
# executables (libmethod, PyPolyFit, test, PolyFit, ...). On ELF systems, global symbols of
# the copies would otherwise be interposed, so that a static object (e.g., the maps of
# OpenglInfo) would be created in one module and destroyed in every module that linked a copy.
set_target_properties(3rd_easy3d PROPERTIES
        FOLDER "3rd_party"
        CXX_VISIBILITY_PRESET hidden
        )

target_include_directories(3rd_easy3d PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})

# 'triangle' for the 2D Delaunay triangulation, 'rply' for the PLY files, 'glew' and 'glfw' for
# the window and the rendering.
target_link_libraries(3rd_easy3d PUBLIC 3rd_triangle 3rd_rply 3rd_glew 3rd_glfw)

if (APPLE)
    # the macOS dialogs use Cocoa and UniformTypeIdentifiers
    target_link_libraries(3rd_easy3d PUBLIC "-framework Cocoa" "-framework UniformTypeIdentifiers")
endif ()

if (MSVC)
    target_compile_definitions(3rd_easy3d PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
endif ()
