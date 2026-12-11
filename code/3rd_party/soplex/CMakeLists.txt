# SoPlex 8.1.0, taken from the release package:
#   https://github.com/scipopt/soplex/releases/tag/v8.1.0
# The sources of the release are header based, so only a few files are compiled.
set(PROJECT_NAME 3rd_soplex)

set(soplex_HEADERS
        src/soplex.h
        src/soplex.hpp
        src/soplex/array.h
        src/soplex/basevectors.h
        src/soplex/changesoplex.hpp
        src/soplex/classarray.h
        src/soplex/classset.h
        src/soplex/clufactor.h
        src/soplex/clufactor.hpp
        src/soplex/clufactor_rational.h
        src/soplex/clufactor_rational.hpp
        src/soplex/cring.h
        src/soplex/dataarray.h
        src/soplex/datahashtable.h
        src/soplex/datakey.h
        src/soplex/dataset.h
        src/soplex/didxset.h
        src/soplex/dsvector.h
        src/soplex/dsvectorbase.h
        src/soplex/dvector.h
        src/soplex/enter.hpp
        src/soplex/exceptions.h
        src/soplex/external/fmt/chrono.h
        src/soplex/external/fmt/color.h
        src/soplex/external/fmt/compile.h
        src/soplex/external/fmt/core.h
        src/soplex/external/fmt/format-inl.h
        src/soplex/external/fmt/format.h
        src/soplex/external/fmt/locale.h
        src/soplex/external/fmt/os.h
        src/soplex/external/fmt/ostream.h
        src/soplex/external/fmt/posix.h
        src/soplex/external/fmt/printf.h
        src/soplex/external/fmt/ranges.h
        src/soplex/external/zstr/strict_fstream.hpp
        src/soplex/external/zstr/zstr.hpp
        src/soplex/fmt.hpp
        src/soplex/idlist.h
        src/soplex/idxset.h
        src/soplex/islist.h
        src/soplex/leave.hpp
        src/soplex/lpcol.h
        src/soplex/lpcolbase.h
        src/soplex/lpcolset.h
        src/soplex/lpcolsetbase.h
        src/soplex/lprow.h
        src/soplex/lprowbase.h
        src/soplex/lprowset.h
        src/soplex/lprowsetbase.h
        src/soplex/mpsinput.h
        src/soplex/nameset.h
        src/soplex/notimer.h
        src/soplex/random.h
        src/soplex/rational.h
        src/soplex/ratrecon.h
        src/soplex/ratrecon.hpp
        src/soplex/slinsolver.h
        src/soplex/slinsolver_rational.h
        src/soplex/slufactor.h
        src/soplex/slufactor.hpp
        src/soplex/slufactor_rational.h
        src/soplex/slufactor_rational.hpp
        src/soplex/sol.h
        src/soplex/solbase.h
        src/soplex/solverational.hpp
        src/soplex/solvereal.hpp
        src/soplex/sorter.h
        src/soplex/spxalloc.h
        src/soplex/spxautopr.h
        src/soplex/spxautopr.hpp
        src/soplex/spxbasis.h
        src/soplex/spxbasis.hpp
        src/soplex/spxboundflippingrt.h
        src/soplex/spxboundflippingrt.hpp
        src/soplex/spxbounds.hpp
        src/soplex/spxchangebasis.hpp
        src/soplex/spxdantzigpr.h
        src/soplex/spxdantzigpr.hpp
        src/soplex/spxdefaultrt.h
        src/soplex/spxdefaultrt.hpp
        src/soplex/spxdefines.h
        src/soplex/spxdefines.hpp
        src/soplex/spxdesc.hpp
        src/soplex/spxdevexpr.h
        src/soplex/spxdevexpr.hpp
        src/soplex/spxequilisc.h
        src/soplex/spxequilisc.hpp
        src/soplex/spxfastrt.h
        src/soplex/spxfastrt.hpp
        src/soplex/spxfileio.h
        src/soplex/spxfileio.hpp
        src/soplex/spxgeometsc.h
        src/soplex/spxgeometsc.hpp
        src/soplex/spxgithash.h
        src/soplex/spxharrisrt.h
        src/soplex/spxharrisrt.hpp
        src/soplex/spxhybridpr.h
        src/soplex/spxhybridpr.hpp
        src/soplex/spxid.h
        src/soplex/spxleastsqsc.h
        src/soplex/spxleastsqsc.hpp
        src/soplex/spxlp.h
        src/soplex/spxlpbase.h
        src/soplex/spxlpbase_rational.hpp
        src/soplex/spxlpbase_real.hpp
        src/soplex/spxmainsm.h
        src/soplex/spxmainsm.hpp
        src/soplex/spxout.h
        src/soplex/spxpapilo.h
        src/soplex/spxparmultpr.h
        src/soplex/spxparmultpr.hpp
        src/soplex/spxpricer.h
        src/soplex/spxquality.hpp
        src/soplex/spxratiotester.h
        src/soplex/spxscaler.h
        src/soplex/spxscaler.hpp
        src/soplex/spxshift.hpp
        src/soplex/spxsimplifier.h
        src/soplex/spxsolve.hpp
        src/soplex/spxsolver.h
        src/soplex/spxsolver.hpp
        src/soplex/spxstarter.h
        src/soplex/spxstarter.hpp
        src/soplex/spxsteepexpr.h
        src/soplex/spxsteeppr.h
        src/soplex/spxsteeppr.hpp
        src/soplex/spxsumst.h
        src/soplex/spxsumst.hpp
        src/soplex/spxvecs.hpp
        src/soplex/spxvectorst.h
        src/soplex/spxvectorst.hpp
        src/soplex/spxweightpr.h
        src/soplex/spxweightpr.hpp
        src/soplex/spxweightst.h
        src/soplex/spxweightst.hpp
        src/soplex/spxwritestate.hpp
        src/soplex/ssvector.h
        src/soplex/ssvectorbase.h
        src/soplex/stablesum.h
        src/soplex/statistics.h
        src/soplex/statistics.hpp
        src/soplex/svector.h
        src/soplex/svectorbase.h
        src/soplex/svset.h
        src/soplex/svsetbase.h
        src/soplex/testsoplex.hpp
        src/soplex/timer.h
        src/soplex/timerfactory.h
        src/soplex/unitvector.h
        src/soplex/unitvectorbase.h
        src/soplex/updatevector.h
        src/soplex/updatevector.hpp
        src/soplex/usertimer.h
        src/soplex/validation.h
        src/soplex/validation.hpp
        src/soplex/vector.h
        src/soplex/vectorbase.h
        src/soplex/wallclocktimer.h
        src/soplex_interface.h
)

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

add_library(${PROJECT_NAME} STATIC ${soplex_SOURCES} ${soplex_HEADERS})
set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "3rd_party")

set_target_properties(${PROJECT_NAME} PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(${PROJECT_NAME} PUBLIC
        ${POLYFIT_3RD_PARTY_DIR}/soplex/src
        ${CMAKE_CURRENT_BINARY_DIR})
