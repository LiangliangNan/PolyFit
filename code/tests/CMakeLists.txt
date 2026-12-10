# The test programs run PolyFit without the user interface.
add_executable(test test.cpp)
set_target_properties(test PROPERTIES FOLDER "Tests")
# 3rd_easy3d brings its own dependencies along.
target_link_libraries(test 3rd_easy3d solver method)
