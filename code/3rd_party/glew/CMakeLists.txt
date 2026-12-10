set(PROJECT_NAME 3rd_glew)

add_library(${PROJECT_NAME} STATIC src/glew.c)

set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "3rd_party")

target_include_directories(${PROJECT_NAME} PUBLIC ${CMAKE_CURRENT_LIST_DIR}/include)

# GLEW_STATIC: the library is linked statically. GLEW_NO_GLU: without the GLU functions.
# GLEW_BUILD: glew.c is compiled here, into the library.
target_compile_definitions(${PROJECT_NAME} PUBLIC GLEW_STATIC GLEW_NO_GLU PRIVATE GLEW_BUILD)

# prefer GLVND
set(OpenGL_GL_PREFERENCE GLVND)
find_package(OpenGL REQUIRED)
if (OPENGL_opengl_LIBRARY)
    set(FOUND_GL_LIBRARIES ${OPENGL_opengl_LIBRARY})
else ()
    set(FOUND_GL_LIBRARIES ${OPENGL_gl_LIBRARY})
endif ()
if (OPENGL_glx_LIBRARY)
    list(APPEND FOUND_GL_LIBRARIES ${OPENGL_glx_LIBRARY})
endif ()
message(STATUS "OpenGL libraries: ${FOUND_GL_LIBRARIES}")
target_link_libraries(${PROJECT_NAME} PUBLIC ${FOUND_GL_LIBRARIES})

if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE
        _CRT_SECURE_NO_WARNINGS
        _CRT_SECURE_NO_DEPRECATE
        )
endif()
