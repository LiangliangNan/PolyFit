get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})


set(solver_HEADERS
        solver_common.h
        linear_program.h
        linear_program_solver.h
        )

set(solver_SOURCES
        linear_program.cpp
        linear_program_io.cpp
        linear_program_solver.cpp
#        linear_program_solver_GLPK.cpp
#        linear_program_solver_LPSOLVE.cpp
        linear_program_solver_SCIP.cpp
        linear_program_solver_GUROBI.cpp
        linear_program_solver_HiGHS.cpp
        )


add_library(${PROJECT_NAME} SHARED ${solver_SOURCES} ${solver_HEADERS})
set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "PolyFit")


target_include_directories(${PROJECT_NAME} PUBLIC ${POLYFIT_INCLUDE_DIR} ${POLYFIT_3RD_PARTY_DIR})
target_include_directories(${PROJECT_NAME} PRIVATE
        ${POLYFIT_3RD_PARTY_DIR}/scip
        ${POLYFIT_3RD_PARTY_DIR}/scip/scip
        )

target_compile_definitions(${PROJECT_NAME} PRIVATE SOLVER_EXPORTS)


if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE
            _CRT_SECURE_NO_WARNINGS
            _CRT_SECURE_NO_DEPRECATE
            )
endif ()


include(../cmake/FindGUROBI.cmake)
if (GUROBI_FOUND AND (NOT (WIN32 AND MINGW))) # the official Gurobi distribution is only for MSVC
    message(STATUS "Gurobi include dir: " ${GUROBI_INCLUDE_DIRS})
    message(STATUS "Gurobi libraries: " ${GUROBI_LIBRARIES})

    target_compile_definitions(${PROJECT_NAME} PUBLIC HAS_GUROBI)

    target_include_directories(${PROJECT_NAME} PRIVATE ${GUROBI_INCLUDE_DIRS})
    target_link_libraries(${PROJECT_NAME} PRIVATE ${GUROBI_LIBRARIES})
endif ()


target_link_libraries(${PROJECT_NAME} PRIVATE
        3rd_highs
        3rd_scip
        3rd_soplex
#        3rd_lpsolve
#        3rd_glpk
        ${CMAKE_DL_LIBS}
        )

# RPATH settings for macOS and Linux
if (APPLE)
    # For macOS, @loader_path ensures the library looks for dependencies relative to the location of the module.
    set_target_properties(${PROJECT_NAME} PROPERTIES
            BUILD_RPATH "@loader_path"
            INSTALL_RPATH "@loader_path"
            )
elseif (UNIX)
    # For Linux, $ORIGIN ensures the library looks for dependencies relative to the location of the module.
    set_target_properties(${PROJECT_NAME} PROPERTIES
            BUILD_RPATH "$ORIGIN"
            INSTALL_RPATH "$ORIGIN"
            )
endif ()
