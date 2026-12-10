/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan and Peter Wonka.
 *      PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *      ICCV 2017.
 *      https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ------------------------------------------------------------------
 \endcond */


#ifndef POLYFIT_SOLVER_COMMON_H
#define POLYFIT_SOLVER_COMMON_H

// The export macros of the solver library. They follow the usual convention: the sources of
// the library are compiled with SOLVER_EXPORTS, the users of the library are not. On Windows the
// library is a DLL, so the macros become __declspec(dllexport) or __declspec(dllimport); on the
// other systems they are empty.

#if defined (_WIN32) || defined (WIN32) || defined (_WIN64) || defined (WIN64)
#    ifdef STATIC_LIB
#        define EXPORT_LIBRARY
#        define IMPORT_LIBRARY
#    else
#        define EXPORT_LIBRARY __declspec( dllexport )
#        define IMPORT_LIBRARY __declspec( dllimport )
#    endif
#else
#    define EXPORT_LIBRARY
#    define IMPORT_LIBRARY
#endif


/**
 * @brief The export macro of a class or a function of the solver library.
 * @details The sources of the library are compiled with SOLVER_EXPORTS, so the macro is the
 *      export macro there. For the users of the library it is the import macro.
 */
# ifdef SOLVER_EXPORTS
#   define SOLVER_API  EXPORT_LIBRARY
# else
#   define SOLVER_API  IMPORT_LIBRARY
# endif


#endif  // POLYFIT_SOLVER_COMMON_H
