# The test programs run PolyFit without the user interface.
add_executable(test test.cpp)
set_target_properties(test PROPERTIES FOLDER "Tests")
# method brings Easy3D, the solver and their dependencies along.
target_link_libraries(test method)
# The default folder of the input files is the data folder of the repository.
target_compile_definitions(test PRIVATE "POLYFIT_ROOT_DIR=\"${POLYFIT_ROOT_DIR}\"")
