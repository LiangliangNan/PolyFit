cmake_minimum_required(VERSION 3.12)

get_filename_component(MODULE_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
set(PROJECT_NAME 3rd_${MODULE_NAME})
project(${PROJECT_NAME})


set(imgui_HEADERS
    imgui.h
    backends/imgui_impl_glfw.h
    backends/imgui_impl_opengl3.h
    )

set(imgui_SOURCES
    imgui.cpp
    imgui_draw.cpp
    imgui_tables.cpp
    imgui_widgets.cpp
    backends/imgui_impl_glfw.cpp
    backends/imgui_impl_opengl3.cpp
    )


add_library(${PROJECT_NAME} STATIC ${imgui_SOURCES} ${imgui_HEADERS})

set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "3rd_party")

target_include_directories(${PROJECT_NAME} PUBLIC
    ${CMAKE_CURRENT_LIST_DIR}
    ${POLYFIT_3RD_PARTY_DIR}/glfw/include)

# the GLFW backend needs the GLFW headers; the OpenGL3 backend loads the OpenGL
# functions with its own loader (imgui_impl_opengl3_loader.h)
target_link_libraries(${PROJECT_NAME} PUBLIC 3rd_glfw)


if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE
        _CRT_SECURE_NO_WARNINGS
        _CRT_SECURE_NO_DEPRECATE
        )
endif()
