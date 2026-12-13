# HiGHS 1.16.1, taken from its release package:
#   https://github.com/ERGO-Code/HiGHS/releases/tag/v1.16.1
set(PROJECT_NAME 3rd_highs)

# The release package brings the list of the sources in cmake/sources.cmake. The paths in that
# file start at the directory of the sources.
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/sources.cmake)
set(HIGHS_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/highs)
set(HIGHS_SOURCES
        ${highs_sources}
        ${cupdlp_sources}
        ${ipx_sources}
        ${basiclu_sources}
        ${hipo_sources}
        ${factor_highs_sources}
        ${hipo_util_sources})
list(TRANSFORM HIGHS_SOURCES PREPEND ${HIGHS_SOURCE_DIR}/)
# HighsExternalApi.cpp calls these two, even when the extra functions are not built as a library.
list(APPEND HIGHS_SOURCES
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/HighsExtrasApi.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/HighsExtrasExternalDeps.cpp)

# The version numbers are in Version.txt ("HIGHS_MAJOR=1" and so on).
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/Version.txt HIGHS_VERSION_LINES)
foreach (part MAJOR MINOR PATCH)
    string(REGEX MATCH "HIGHS_${part}=([0-9]+)" ignore "${HIGHS_VERSION_LINES}")
    set(HIGHS_VERSION_${part} ${CMAKE_MATCH_1})
endforeach ()

# HiGHS tests these capabilities with a compile test in its own build, and the release
# package does not bring that test. Without the test the hot code uses slower fallbacks:
# the hash tables count bits with an unrolled loop, and the spin locks call
# std::this_thread::yield(), which is a system call on Windows x64, instead of the pause
# hint of the processor.
include(CheckCXXSourceCompiles)
check_cxx_source_compiles("
    #include <immintrin.h>
    int main() { _mm_pause(); return 0; }"
    HIGHS_HAVE_MM_PAUSE)
if (MSVC)
    check_cxx_source_compiles("
        #include <intrin.h>
        int main() {
            unsigned long x = 5, y = 0;
            _BitScanReverse(&y, x);
            _BitScanReverse64(&y, x);
            return 0;
        }"
        HIGHS_HAVE_BITSCAN_REVERSE)
else ()
    check_cxx_source_compiles("
        #include <cstdint>
        int main() {
            unsigned int x = 5;
            unsigned long long y = 0;
            x = __builtin_clz(x);
            x = __builtin_clzll(y);
            return 0;
        }"
        HIGHS_HAVE_BUILTIN_CLZ)
endif ()

# The configuration header is made at build time, because the release package has no HConfig.h.
# CUPDLP_CPU: the solver of the first order runs on the processor, not on a graphics card.
set(CUPDLP_CPU ON)
set(HIGHS_GITHASH "NoGitInfo")
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/highs/HConfig.h.in
        ${CMAKE_CURRENT_BINARY_DIR}/HConfig.h @ONLY)

add_library(${PROJECT_NAME} STATIC ${HIGHS_SOURCES})

set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "3rd_party"
        POSITION_INDEPENDENT_CODE ON)

# The version string that the interface of the extra functions prints.
target_compile_definitions(${PROJECT_NAME} PRIVATE
        HIGHS_EXTRAS_VERSION="${HIGHS_VERSION_MAJOR}.${HIGHS_VERSION_MINOR}.${HIGHS_VERSION_PATCH}")

# The binary directory is in the include dirs because the headers include "HConfig.h".
target_include_directories(${PROJECT_NAME} PUBLIC
        ${HIGHS_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/extern
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/zstr
        ${CMAKE_CURRENT_BINARY_DIR}
        )

if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
endif ()
