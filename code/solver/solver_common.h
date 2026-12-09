#ifndef _SOLVER_COMMON_H_
#define _SOLVER_COMMON_H_

// The export macros of the solver library. They follow the usual convention: the sources of
// the library are compiled with SOLVER_EXPORTS, the users of the library are not.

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


# ifdef SOLVER_EXPORTS
#   define SOLVER_API  EXPORT_LIBRARY
# else
#   define SOLVER_API  IMPORT_LIBRARY
# endif


#endif
