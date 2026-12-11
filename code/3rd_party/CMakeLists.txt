### third party libraries
# Each module puts its targets in the folder "3rd_party" of the IDE, see its CMakeLists.txt.
add_subdirectory(glew)

# GLFW: the window and OpenGL context of the viewer
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
add_subdirectory(glfw)

add_subdirectory(rply)
add_subdirectory(imgui)

# the solvers of the binary programs, and 'triangle' for the 2D Delaunay triangulation
# SoPlex comes first: the LP interface of SCIP uses it.
add_subdirectory(soplex)
add_subdirectory(scip)
add_subdirectory(highs)
add_subdirectory(triangle)

# the Python bindings
add_subdirectory(pybind11)

# Easy3D: one target, 3rd_easy3d
add_subdirectory(easy3d)