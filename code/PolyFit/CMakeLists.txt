get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})

set(${PROJECT_NAME}_HEADERS
    icons.h
    macos_dialog_helper.h
    polyfit_viewer.h
    render_utils.h
    stb_image.h
    weight_panel.h
    )

set(${PROJECT_NAME}_SOURCES
    icons.cpp
    macos_dialog_helper.cpp
    main.cpp
    polyfit_viewer.cpp
    polyfit_viewer_ui.cpp
    render_utils.cpp
    weight_panel.cpp
    )

# The activation of the application is written in Objective-C++ on macOS.
if (APPLE)
    set_source_files_properties(macos_dialog_helper.cpp PROPERTIES COMPILE_FLAGS "-x objective-c++")
endif ()

if (APPLE)
    # set also the icon
    set(${PROJECT_NAME}_ICON ${CMAKE_CURRENT_SOURCE_DIR}/Resources/PolyFit.icns)
    set_source_files_properties(${${PROJECT_NAME}_ICON} PROPERTIES MACOSX_PACKAGE_LOCATION "Resources")

    add_executable(${PROJECT_NAME} MACOSX_BUNDLE ${${PROJECT_NAME}_ICON}
        ${${PROJECT_NAME}_HEADERS} ${${PROJECT_NAME}_SOURCES})

    ## Note: On macOS, high-DPI support is enabled by settings in the Info.plist file.
    ## The bundle identifier is required: macOS does not run the native file dialogs of
    ## an application that has none.
    set_target_properties(${PROJECT_NAME} PROPERTIES
            INSTALL_RPATH "@executable_path/../Frameworks"
            MACOSX_BUNDLE_BUNDLE_NAME ${PROJECT_NAME}
            MACOSX_BUNDLE_INFO_PLIST "${CMAKE_CURRENT_SOURCE_DIR}/Mac/PolyFit.plist"
            MACOSX_BUNDLE_ICON_FILE PolyFit.icns
            MACOSX_BUNDLE_GUI_IDENTIFIER "com.polyfit.app"
            MACOSX_BUNDLE_INFO_STRING "Polygonal Surface Reconstruction from Point Clouds"
            MACOSX_BUNDLE_SHORT_VERSION_STRING "${PolyFit_VERSION_STRING}"
            MACOSX_BUNDLE_LONG_VERSION_STRING "${PolyFit_VERSION_STRING}"
            MACOSX_BUNDLE_BUNDLE_VERSION "${PolyFit_VERSION_MAJOR}.${PolyFit_VERSION_MINOR}"
            )
else()
    add_executable(${PROJECT_NAME} ${${PROJECT_NAME}_HEADERS} ${${PROJECT_NAME}_SOURCES})
endif()


set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "PolyFit")
target_include_directories(${PROJECT_NAME} PRIVATE ${POLYFIT_INCLUDE_DIR})

target_link_libraries(${PROJECT_NAME} basic math model method easy3d_viewer 3rd_imgui 3rd_glew glfw)

# The shaders and the icons are loaded at run time from the folder 'resources' next to
# the executable.
add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/Resources/shaders
        $<TARGET_FILE_DIR:${PROJECT_NAME}>/resources/shaders
        COMMENT "Copying the shaders next to the executable")

add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/Resources/icons
        $<TARGET_FILE_DIR:${PROJECT_NAME}>/resources/icons
        COMMENT "Copying the icons next to the executable")
