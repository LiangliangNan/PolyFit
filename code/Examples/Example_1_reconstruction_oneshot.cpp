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


#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/fileio/point_cloud_io.h>
#include <easy3d/fileio/surface_mesh_io.h>
#include <easy3d/util/color.h>

#include <method/hypothesis_generator.h>
#include <method/reconstruction.h>
#include <method/vertex_group.h>

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>




int main(int argc, char **argv)
{
    // input point cloud file name
    const std::string input_file = (argc > 1) ? argv[1] : std::string(POLYFIT_ROOT_DIR) + "/data/toy_data.bvg";
    // output mesh file name
    const std::string output_file = (argc > 2) ? argv[2] : std::string(POLYFIT_ROOT_DIR) + "/data/toy_data-result.obj";

    // load point cloud from file
    auto point_cloud = easy3d::PointCloudIO::load(input_file);
    if (!point_cloud) {
        std::cerr << "failed loading point cloud from file: " << input_file << std::endl;
        return EXIT_FAILURE;
    }
    HypothesisGenerator::build_vertex_groups(point_cloud.get());

    // reconstruction
    auto mesh = reconstruct(
            point_cloud.get(),
            LinearProgramSolver::SCIP, // (GUROBI requires a license, which is free for research and education)
            0.43f,  // Weight of data_fitting
            0.27f,  // Weight of model_coverage
            0.3f    // Weight of model_complexity
    );

    if (!mesh) {
        std::cerr << "Reconstruction failed" << std::endl;
        return EXIT_FAILURE;
    }
    // now we don't need the point cloud anymore, and it can be released
    point_cloud.reset();

    std::cout << "Reconstructed mesh has " << mesh->n_faces() << " faces" << std::endl;
    if (easy3d::SurfaceMeshIO::save(output_file, mesh)) {
        std::cout << "Reconstructed model saved to file: " << output_file << std::endl;
        delete mesh;
        return EXIT_SUCCESS;
    }
    else {
        std::cerr << "Failed saving reconstructed model to file: " << output_file << std::endl;
        return EXIT_FAILURE;
    }
}
