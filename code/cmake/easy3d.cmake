# Easy3D (the early copy in 3rd_party/easy3d) is built here and not from the CMakeLists
# files of that copy: it is a source snapshot, and the targets below only need its
# sources and the include directory of the 'code' folder (the headers are included as
# <easy3d/...> and <3rd_party/...>).
#
# Of the 'algo' module, only the 2D Delaunay triangulation, the alpha shape mesh built on it
# and the kd-tree search are built: the other algorithms need libraries that are not part of
# this copy.

set(EASY3D_DIR ${POLYFIT_3RD_PARTY_DIR}/easy3d)

set(EASY3D_CORE_SOURCES
    ${EASY3D_DIR}/core/graph.cpp
    ${EASY3D_DIR}/core/point_cloud.cpp
    ${EASY3D_DIR}/core/surface_mesh.cpp
    )

set(EASY3D_UTIL_SOURCES
    ${EASY3D_DIR}/util/chrono_watch.cpp
    ${EASY3D_DIR}/util/file_system.cpp
    ${EASY3D_DIR}/util/stop_watch.cpp
    ${EASY3D_DIR}/util/string.cpp
    )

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

# 'texture.cpp' is not built: it belongs to a later version of Easy3D and needs the
# private headers 'Texture_p.h' and 'Texturehelper_p.h', which are not in this copy.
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

# ------------------------------------------------------------------------------
# algo: the 2D Delaunay triangulation, which uses 'triangle', the alpha shape mesh
# built on it, and the kd-tree search

add_library(easy3d_algo STATIC
    ${EASY3D_DIR}/algo/alpha_shape_mesh.cpp
    ${EASY3D_DIR}/algo/delaunay.cpp
    ${EASY3D_DIR}/algo/delaunay_2d.cpp
    ${EASY3D_DIR}/algo/kdtree/kdTree.cpp
    ${EASY3D_DIR}/algo/kdtree_search.cpp
    )
set_target_properties(easy3d_algo PROPERTIES FOLDER "3rd_party/easy3d")
target_include_directories(easy3d_algo PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})
target_link_libraries(easy3d_algo PUBLIC easy3d_core easy3d_util 3rd_triangle)

find_package(Threads REQUIRED)

# ------------------------------------------------------------------------------
# core: the data structures (point clouds, surface meshes, graphs, ...)

add_library(easy3d_core STATIC ${EASY3D_CORE_SOURCES})
set_target_properties(easy3d_core PROPERTIES FOLDER "3rd_party/easy3d")
target_include_directories(easy3d_core PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})

# ------------------------------------------------------------------------------
# util: file system, strings, timers and the native dialogs

add_library(easy3d_util STATIC ${EASY3D_UTIL_SOURCES})
set_target_properties(easy3d_util PROPERTIES FOLDER "3rd_party/easy3d")
target_include_directories(easy3d_util PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})

if (APPLE)
    # the macOS dialogs use Cocoa and UniformTypeIdentifiers
    target_link_libraries(easy3d_util PUBLIC "-framework Cocoa" "-framework UniformTypeIdentifiers")
endif ()

# ------------------------------------------------------------------------------
# fileio: the readers and writers of point clouds, surface meshes and graphs

add_library(easy3d_fileio STATIC ${EASY3D_FILEIO_SOURCES})
set_target_properties(easy3d_fileio PROPERTIES FOLDER "3rd_party/easy3d")
target_include_directories(easy3d_fileio PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})
target_link_libraries(easy3d_fileio PUBLIC easy3d_core easy3d_util 3rd_rply)

# ------------------------------------------------------------------------------
# viewer: the window, the camera, the shaders and the rendering

add_library(easy3d_viewer STATIC ${EASY3D_VIEWER_SOURCES})
set_target_properties(easy3d_viewer PROPERTIES FOLDER "3rd_party/easy3d")
target_include_directories(easy3d_viewer PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})
target_link_libraries(easy3d_viewer PUBLIC 3rd_glew 3rd_glfw easy3d_core easy3d_util easy3d_fileio)

if (MSVC)
    foreach (target easy3d_core easy3d_util easy3d_fileio easy3d_viewer easy3d_algo)
        target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
    endforeach ()
endif ()
