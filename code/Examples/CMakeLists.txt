set(PROJECT_NAME Example_1_reconstruction_oneshot)
add_executable(${PROJECT_NAME} ${PROJECT_NAME}.cpp)
set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "Examples")
# easy3d_fileio brings easy3d_core and easy3d_util along.
target_link_libraries(${PROJECT_NAME} easy3d_fileio solver method)
target_compile_definitions(${PROJECT_NAME} PRIVATE "POLYFIT_ROOT_DIR=\"${POLYFIT_ROOT_DIR}\"")

set(PROJECT_NAME Example_2_reconstruction_with_intermediate_steps)
add_executable(${PROJECT_NAME} ${PROJECT_NAME}.cpp)
set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "Examples")
target_link_libraries(${PROJECT_NAME} easy3d_fileio solver method)
target_compile_definitions(${PROJECT_NAME} PRIVATE "POLYFIT_ROOT_DIR=\"${POLYFIT_ROOT_DIR}\"")
