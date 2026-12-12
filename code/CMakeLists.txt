cmake_minimum_required(VERSION 3.12)

if (APPLE)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "15.0" CACHE STRING "Minimum OS X deployment version" FORCE)
    message(STATUS "Minimum OS X deployment version: ${CMAKE_OSX_DEPLOYMENT_TARGET}")
endif ()

set(PolyFit_VERSION_MAJOR 1)
set(PolyFit_VERSION_MINOR 7)
set(PolyFit_VERSION_PATCH 0)
set(PolyFit_VERSION_STRING ${PolyFit_VERSION_MAJOR}.${PolyFit_VERSION_MINOR}.${PolyFit_VERSION_PATCH})
set(PolyFit_VERSION_NUMBER 10${PolyFit_VERSION_MAJOR}0${PolyFit_VERSION_MINOR}0${PolyFit_VERSION_PATCH})

project(PolyFit VERSION ${PolyFit_VERSION_STRING})

# One shouldn't generate the BUILD project directly in the SOURCES folder!
if (${CMAKE_CURRENT_BINARY_DIR} STREQUAL ${CMAKE_CURRENT_SOURCE_DIR})
    if (NOT SAME_BUILD_AND_SOURCE_FOLDER_WARNING_ALREADY_ISSUED)
        # Warn only once: configuring again is the documented way to proceed with an in-source build.
        message(WARNING "It is not advised to BUILD the binaries directly in the SOURCE folder!\n If you want to proceed with this option, just CONFIGURE the project once again")
        set(SAME_BUILD_AND_SOURCE_FOLDER_WARNING_ALREADY_ISSUED TRUE CACHE INTERNAL "In-source build warning already issued")
    endif ()
endif ()

################################################################################

# SCIP 10 needs C++14; the other modules build with it too.
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# The static libraries (the Easy3D modules, lib3rd_rply, the solvers) are linked into shared
# libraries: libsolver, libmethod and the Python module. On Linux and the other ELF systems
# their objects must be position independent for that link, so ask for it for every target.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if (MSVC)
    # The /MP flag is available and works as intended with the MSVC compiler
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /MP")
elseif (NOT DEFINED CMAKE_BUILD_PARALLEL_LEVEL)
    # Build with 8 threads unless the environment sets the number.
    set(CMAKE_BUILD_PARALLEL_LEVEL 8)
endif ()

################################################################################

# Detects whether this is a top-level project
if (CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(POLYFIT_TOPLEVEL_PROJECT ON)
else ()
    set(POLYFIT_TOPLEVEL_PROJECT OFF)
endif ()

set_property(GLOBAL PROPERTY USE_FOLDERS ON)

################################################################################
### Where to put the libraries
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

### Configuration
set(POLYFIT_CODE_DIR ${CMAKE_CURRENT_LIST_DIR})
set(POLYFIT_INCLUDE_DIR ${POLYFIT_CODE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
set(POLYFIT_3RD_PARTY_DIR ${POLYFIT_CODE_DIR}/3rd_party)

### conditionally compile certain modules depending on libraries found on the system
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_LIST_DIR}/cmake)

if (POLICY CMP0167)
    cmake_policy(SET CMP0167 NEW)
endif ()

################################################################################

### third party libraries
# Each module puts its targets in the folder "3rd_party" of the IDE, see its CMakeLists.txt.
add_subdirectory(3rd_party)

### PolyFit libraries
add_subdirectory(solver)
add_subdirectory(method)

### PolyFit applications
add_subdirectory(Examples)
add_subdirectory(PolyFit)


# Python bindings and examples. OFF: a build needs the applications only. The CI
# turns them on.
option(POLYFIT_BUILD_PYTHON_BINDINGS "Build the Python bindings and their package" OFF)
# Tests. OFF by default; the CI turns them on.
option(POLYFIT_BUILD_TESTS "Build the tests" OFF)

if (POLYFIT_BUILD_PYTHON_BINDINGS)
    add_subdirectory(python)
endif ()

if (POLYFIT_BUILD_TESTS)
    add_subdirectory(tests)
endif ()