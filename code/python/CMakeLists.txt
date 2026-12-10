cmake_minimum_required(VERSION 3.12)
project(PyPolyFit)

set(CMAKE_CXX_STANDARD 11)  # pybind11 needs C++14 only if you use pybind11::overload_cast<...>

pybind11_add_module(${PROJECT_NAME} MODULE bindings/polyfit.cpp)
# 3rd_easy3d brings its own dependencies along.
target_link_libraries(${PROJECT_NAME} PRIVATE 3rd_easy3d solver method)
target_include_directories(${PROJECT_NAME} PRIVATE ${POLYFIT_INCLUDE_DIR})
target_compile_definitions(${PROJECT_NAME} PRIVATE PYBIND11_SIMPLE_GIL_SAFE_ABI) # to use the Python Stable ABI

set(POLYFIT_MODULE_NAME "PyPolyFit") # Sets the base name of the output file
target_compile_definitions(${PROJECT_NAME} PUBLIC "PyPolyFit_NAME=${POLYFIT_MODULE_NAME}")

# Platform-specific suffix for Python extensions
if(CMAKE_SYSTEM_NAME STREQUAL "Windows")
    set(POLYFIT_MODULE_SUFFIX ".pyd")
    set_target_properties(${PROJECT_NAME} PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}) # put it together with exes/dlls
else()
    set(POLYFIT_MODULE_SUFFIX ".so")
endif()
# Set the target properties with the computed suffix
set_target_properties(${PROJECT_NAME} PROPERTIES
        OUTPUT_NAME ${POLYFIT_MODULE_NAME}  # Sets the base name of the output file
        SUFFIX "${POLYFIT_MODULE_SUFFIX}"   # Use the computed suffix
        FOLDER "python"
        )

# The code below is not necessary to build the bindings: it puts the generated module in a
# Python package, so that the module can be installed.

# Put the module and the libraries it needs into the Python package (deploy.py resolves them).
function(deploy target destination)
    if (WIN32)  # MSVC or MINGW
        add_custom_command(TARGET ${target} POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E make_directory ${destination}
                COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:${target}> ${destination}
                COMMAND ${CMAKE_COMMAND} -E echo "Copying runtime DLLs of ${target} to ${destination}..."
                COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_LIST_DIR}/deploy.py $<TARGET_FILE:${target}>  ${destination}
                #ToDo: change PYTHON_RUNTIME_DLL to PYTHON_LIBRARIES, so that it works on all platforms?
                COMMAND ${CMAKE_COMMAND} -E echo "Copying Python runtime DLL ${PYTHON_RUNTIME_DLL} to ${destination}..."
                COMMAND ${CMAKE_COMMAND} -E copy_if_different ${PYTHON_RUNTIME_DLL} ${destination}
                COMMAND_EXPAND_LISTS
        )
    else () # macOS and Linux
        add_custom_command(TARGET ${target} POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E make_directory ${destination}
                COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:${target}> ${destination}
                COMMAND ${CMAKE_COMMAND} -E echo "Copying runtime dependencies of ${target} to ${destination}..."
                COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_LIST_DIR}/deploy.py $<TARGET_FILE:${target}>  ${destination}
                COMMAND ${CMAKE_COMMAND} -E echo "Copying Python runtime library ${PYTHON_LIBRARIES} to ${destination}..."
                COMMAND ${CMAKE_COMMAND} -E copy_if_different ${PYTHON_LIBRARIES} ${destination}
                COMMAND_EXPAND_LISTS
        )
    endif ()
endfunction()
# Use the above function to deploy polyfit python module and its dependencies to the Python package directory.
set(POLYFIT_PYTHON_PACKAGE_DIR "${CMAKE_LIBRARY_OUTPUT_DIRECTORY}/python")
deploy(${PROJECT_NAME} ${POLYFIT_PYTHON_PACKAGE_DIR}/polyfit)

# Configure and create pyproject.toml
configure_file(${CMAKE_CURRENT_LIST_DIR}/pyproject.toml.in ${POLYFIT_PYTHON_PACKAGE_DIR}/pyproject.toml @ONLY)

# Copy the readme file
file(COPY ${CMAKE_CURRENT_LIST_DIR}/README.md DESTINATION ${POLYFIT_PYTHON_PACKAGE_DIR})
# Copy the license file
file(COPY ${POLYFIT_ROOT_DIR}/LICENSE DESTINATION ${POLYFIT_PYTHON_PACKAGE_DIR}/polyfit)

# Generate the __init__.py file for the Python package
file(WRITE ${POLYFIT_PYTHON_PACKAGE_DIR}/polyfit/__init__.py
        "# Alias for the ${POLYFIT_MODULE_NAME} module\n"
        "import os\n"
        "\n"
        "try:\n"
        "    from .${POLYFIT_MODULE_NAME} import *\n"
        "except ImportError:\n"
        "    from ${POLYFIT_MODULE_NAME} import *\n"
        )