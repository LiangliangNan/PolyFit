cmake_minimum_required(VERSION 3.12)

get_filename_component(MODULE_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
set(PROJECT_NAME easy3d_${MODULE_NAME})
project(${PROJECT_NAME})


set(${PROJECT_NAME}_HEADERS
    chrono_watch.h
    dialogs.h
    file_system.h
    line_stream.h
    stop_watch.h
    string.h
    timer.h
    )

set(${PROJECT_NAME}_SOURCES
    file_system.cpp
    chrono_watch.cpp
    stop_watch.cpp
    string.cpp
    )

# The dialogs are implemented once per platform: the build compiles that platform's implementation and
# later applies what it needs (see the end of this file).
if (WIN32)
    list(APPEND ${PROJECT_NAME}_SOURCES dialogs/dialogs_win32.cpp)
    # No Windows library is linked for the dialogs: COM, the shell and the task dialog are reached
    # through entry points the implementation looks up at run time (see dialogs/dialogs_win32.cpp),
    # so the library loads in any process. A static import of TaskDialogIndirect() in particular
    # binds ordinal 345, an export only ComCtl32 v6 (reached through an application manifest) has,
    # which made the library unloadable everywhere else.
elseif (APPLE)
    list(APPEND ${PROJECT_NAME}_SOURCES dialogs/dialogs_macos.cpp)
    # Objective-C++, which the compiler accepts when told the language.
    set_source_files_properties(${dialog_source} PROPERTIES COMPILE_OPTIONS "-x;objective-c++")
    set(dialog_libraries "-framework Cocoa" "-framework UniformTypeIdentifiers")
else ()
    list(APPEND ${PROJECT_NAME}_SOURCES dialogs/dialogs_linux.cpp)
    # GTK draws the dialogs when its development files are installed, otherwise the desktop's helper
    # programs do (zenity or kdialog), so a build machine without a GUI toolkit still configures.
    find_package(PkgConfig QUIET)
    if (PkgConfig_FOUND)
        pkg_check_modules(GTK3 QUIET gtk+-3.0 gio-2.0)
    endif ()
    if (GTK3_FOUND)
        set(dialog_definitions EASY3D_WITH_GTK)
        set(dialog_includes ${GTK3_INCLUDE_DIRS})
        set(dialog_libraries ${GTK3_LIBRARIES})
        message(STATUS "Easy3D dialogs: using GTK3")
    else ()
        message(STATUS "Easy3D dialogs: GTK3 not found, using zenity or kdialog")
    endif ()
endif ()

add_library(${PROJECT_NAME} STATIC ${${PROJECT_NAME}_SOURCES} ${${PROJECT_NAME}_HEADERS} )
set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "3rd_party/easy3d")
target_include_directories(${PROJECT_NAME} PUBLIC ${POLYFIT_CODE_DIR} ${POLYFIT_3RD_PARTY_DIR})

if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
endif ()
