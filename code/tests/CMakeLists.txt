# The test programs run PolyFit without the user interface.
add_executable(test test.cpp)
set_target_properties(test PROPERTIES FOLDER "Tests")
# 3rd_easy3d brings its own dependencies along.
target_link_libraries(test 3rd_easy3d solver method)
# The default folder of the input files is the data folder of the repository.
target_compile_definitions(test PRIVATE "POLYFIT_ROOT_DIR=\"${POLYFIT_ROOT_DIR}\"")
