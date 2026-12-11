# SoPlex 8.1.0, taken from the release package:
#   https://github.com/scipopt/soplex/releases/tag/v8.1.0
# The sources of the release are header based, so only a few files are compiled.
set(PROJECT_NAME 3rd_soplex)

set(soplex_SOURCES
        src/soplex/didxset.cpp
        src/soplex/idxset.cpp
        src/soplex/mpsinput.cpp
        src/soplex/nameset.cpp
        src/soplex/spxdefines.cpp
        src/soplex/spxgithash.cpp
        src/soplex/spxid.cpp
        src/soplex/spxout.cpp
        src/soplex/usertimer.cpp
        src/soplex/wallclocktimer.cpp
        src/soplex_interface.cpp
)

# The configuration header of SoPlex only turns optional features on (GMP, ZLIB, Boost, fmt).
# None of them is used here, so the header is made without them. The git hash is not known
# outside the SoPlex repository, so it is a fixed text.
set(SOPLEX_VERSION_MAJOR 8)
set(SOPLEX_VERSION_MINOR 1)
set(SOPLEX_VERSION_PATCH 0)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/src/soplex/config.h.in
        ${CMAKE_CURRENT_BINARY_DIR}/soplex/config.h @ONLY)
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/soplex/git_hash.cpp "#define SPX_GITHASH \"NoGitInfo\"\n")

add_library(${PROJECT_NAME} STATIC ${soplex_SOURCES})
set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "3rd_party"
        POSITION_INDEPENDENT_CODE ON)

target_include_directories(${PROJECT_NAME} PUBLIC
        ${POLYFIT_3RD_PARTY_DIR}/soplex/src
        ${CMAKE_CURRENT_BINARY_DIR})
