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

#include <easy3d/util/file_system.h>

#include <basic/attribute_serializer.h>
#include <basic/basic_types.h>
#include <basic/logger.h>
#include <basic/progress.h>

#include "polyfit_viewer.h"


int main(int argc, char** argv) {
    srand(static_cast<unsigned int>(time(nullptr)));

    // ---- the log file, next to the executable ----
    Logger::initialize();
    const std::string log_file = easy3d::file_system::executable_directory() + "/PolyFit.log";
    Logger::instance()->set_value(Logger::LOG_REGISTER_FEATURES, "*");  // log everything
    Logger::instance()->set_value(Logger::LOG_FILE_NAME, log_file);
    Logger::out("") << "--- started at: " << String::from_current_time() << " ---" << std::endl;

    // ---- the attribute types of the PolyFit files ----
    AttributeSerializer::initialize();

    register_attribute_type<int>("int");
    register_attribute_type<float>("float");
    register_attribute_type<double>("double");
    register_attribute_type<bool>("bool");
    register_attribute_type<std::string>("string");
    register_attribute_type<vec2>("vec2");
    register_attribute_type<vec3>("vec3");
    register_attribute_type<vec4>("vec4");
    register_attribute_type<mat2>("mat2");
    register_attribute_type<mat3>("mat3");
    register_attribute_type<mat4>("mat4");
    register_attribute_type<Color>("Color");

    // ensure backward compatibility with .eobj files generated before.
    // PointXd/VectorXd do not exist anymore.
    register_attribute_type_alias("Vector2d", "vec2");
    register_attribute_type_alias("Vector3d", "vec3");
    register_attribute_type_alias("Point2d", "vec2");
    register_attribute_type_alias("Point3d", "vec3");

    // ---- the application ----
    int result = EXIT_SUCCESS;
    try {
        PolyFitViewer viewer;
        if (argc > 1)
            viewer.open_file(argv[1]);
        if (argc > 2)   // save one frame into an image and quit
            viewer.set_snapshot_and_quit(argv[2]);
        viewer.run();
    }
    catch (const std::exception& e) {
        std::cerr << "PolyFit failed to start: " << e.what() << std::endl;
        result = EXIT_FAILURE;
    }

    AttributeSerializer::terminate();
    Progress::terminate();
    Logger::terminate();

    return result;
}
