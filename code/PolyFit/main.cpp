/* ---------------------------------------------------------------------------
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 *
 *     Liangliang Nan and Peter Wonka.
 *     PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *     ICCV 2017.
 *
 *  For more information:
 *  https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ---------------------------------------------------------------------------
 */

#include <cstdlib>
#include <ctime>
#include <iostream>

#include "polyfit_viewer.h"


int main(int argc, char** argv) {
    srand(static_cast<unsigned int>(time(nullptr)));

    int result = EXIT_SUCCESS;
    try {
        PolyFitViewer viewer;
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
