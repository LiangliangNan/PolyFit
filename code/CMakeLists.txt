cmake_minimum_required(VERSION 3.12)

if (APPLE)
        set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum OS X deployment version" FORCE)
        message(STATUS "Minimum OS X deployment version: ${CMAKE_OSX_DEPLOYMENT_TARGET}")
endif ()

set(PolyFit_VERSION_MAJOR 1)
set(PolyFit_VERSION_MINOR 6)
set(PolyFit_VERSION_PATCH 0)
set(PolyFit_VERSION_STRING ${PolyFit_VERSION_MAJOR}.${PolyFit_VERSION_MINOR}.${PolyFit_VERSION_PATCH})
set(PolyFit_VERSION_NUMBER 10${PolyFit_VERSION_MAJOR}0${PolyFit_VERSION_MINOR}0${PolyFit_VERSION_PATCH})

project(PolyFit VERSION ${PolyFit_VERSION_STRING})

# One shouldn't generate the BUILD project directly in the SOURCES folder!
if ( ${CMAKE_CURRENT_BINARY_DIR} STREQUAL ${CMAKE_CURRENT_SOURCE_DIR} )
        if ( NOT SAME_BUILD_AND_SOURCE_FOLDER_WARNING_ALREADY_ISSUED )
                # Warn only once: configuring again is the documented way to proceed with an in-source build.
                message(WARNING "It is not advised to BUILD the binaries directly in the SOURCE folder!\n If you want to proceed with this option, just CONFIGURE the project once again" )
                set( SAME_BUILD_AND_SOURCE_FOLDER_WARNING_ALREADY_ISSUED TRUE CACHE INTERNAL "In-source build warning already issued" )
        endif()
endif()

################################################################################

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(MSVC)
        # The /MP flag is available and works as intended with the MSVC compiler
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /MP")
elseif(NOT DEFINED CMAKE_BUILD_PARALLEL_LEVEL)
        # Use build system parallelism (e.g., `make -j` or `ninja`)
        set(CMAKE_BUILD_PARALLEL_LEVEL 8) # Example: Use 8 threads
endif()

################################################################################

# Detects whether this is a top-level project
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
        set(POLYFIT_TOPLEVEL_PROJECT ON)
else()
        set(POLYFIT_TOPLEVEL_PROJECT OFF)
endif()

set_property(GLOBAL PROPERTY USE_FOLDERS ON)

################################################################################
### Where to put the libraries
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

### Configuration
set(POLYFIT_CODE_DIR       ${CMAKE_CURRENT_LIST_DIR})
set(POLYFIT_INCLUDE_DIR    ${POLYFIT_CODE_DIR}  ${CMAKE_CURRENT_BINARY_DIR})
set(POLYFIT_3RD_PARTY_DIR  ${POLYFIT_CODE_DIR}/3rd_party)

### conditionally compile certain modules depending on libraries found on the system
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_LIST_DIR}/cmake)

if (POLICY CMP0167)
        cmake_policy(SET CMP0167 NEW)
endif ()

################################################################################

### third party libraries
# Each module puts its targets in the folder "3rd_party" of the IDE, see its CMakeLists.txt.
add_subdirectory(3rd_party/glew)

# GLFW: the window and OpenGL context of the viewer
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
add_subdirectory(3rd_party/glfw)

add_subdirectory(3rd_party/rply)
add_subdirectory(3rd_party/imgui)

# Easy3D: the targets are defined here, see the comments in the file
include(${CMAKE_CURRENT_LIST_DIR}/cmake/easy3d.cmake)

add_subdirectory(3rd_party/scip)
add_subdirectory(3rd_party/soplex)
add_subdirectory(3rd_party/triangle)
add_subdirectory(3rd_party/pybind11)

### PolyFit libraries
add_subdirectory(solver)
add_subdirectory(method)

### PolyFit applications
add_subdirectory(Examples)
add_subdirectory(PolyFit)

# Python bindings and examples. Turn them off for a build that needs the applications only.
option(POLYFIT_BUILD_PYTHON_BINDINGS "Build the Python bindings and their package" ON)
if (POLYFIT_BUILD_PYTHON_BINDINGS)
        add_subdirectory(python)
endif ()

