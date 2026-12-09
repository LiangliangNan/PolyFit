cmake_minimum_required(VERSION 3.12)

set(PROJECT_NAME 3rd_rply)
project(${PROJECT_NAME})

add_library(${PROJECT_NAME} STATIC rply.c rply.h)

set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "3rd_party")
target_include_directories(${PROJECT_NAME} PUBLIC ${CMAKE_CURRENT_LIST_DIR})

if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
endif ()
