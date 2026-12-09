# Easy3D (early version) as used by PolyFit.
#
# The modules below are self-contained: they only need the include directory of the
# PolyFit 'code' folder (POLYFIT_CODE_DIR), because the headers are included as
# <easy3d/...> and <3rd_party/...>.
#
# The 'algo' module is not built: it needs a kd-tree library that is not part of this copy.

add_subdirectory(core)
add_subdirectory(util)
add_subdirectory(fileio)
add_subdirectory(viewer)
