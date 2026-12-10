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


#include <cstdlib>
#include <ctime>
#include <iostream>
#include <string>

#include <easy3d/util/file_system.h>

#include "polyfit_viewer.h"


int main(int argc, char** argv) {
    srand(static_cast<unsigned int>(time(nullptr)));

    int result = EXIT_SUCCESS;
    try {
        // The viewer changes the working directory to the Resources folder of the bundle and owns
        // the log, so it gets the name of the log file in the directory the application was
        // started from.
        const std::string log_file = easy3d::file_system::current_working_directory() + "/PolyFit.log";
        PolyFitViewer viewer(log_file);
        if (argc > 1)
            viewer.open_file(argv[1]);
        viewer.run();
    }
    catch (const std::exception& e) {
        std::cerr << "PolyFit failed to start: " << e.what() << std::endl;
        result = EXIT_FAILURE;
    }

    return result;
}
