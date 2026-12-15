# The examples run one reconstruction of a point cloud, without the user interface.
foreach(example
        Example_1_reconstruction_oneshot
        Example_2_reconstruction_with_intermediate_steps)
    add_executable(${example} ${example}.cpp)
    set_target_properties(${example} PROPERTIES FOLDER "Examples")
    # method brings Easy3D, the solver and their dependencies along.
    target_link_libraries(${example} method)
    target_compile_definitions(${example} PRIVATE "POLYFIT_ROOT_DIR=\"${POLYFIT_ROOT_DIR}\"")
endforeach()
