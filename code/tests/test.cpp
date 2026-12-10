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
#include <easy3d/util/file_system.h>

#include <method/hypothesis_generator.h>
#include <method/reconstruction.h>
#include <method/polygonalizer.h>

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>


/**
 * @brief Reads the weights of the three objective terms from the name of a file.
 * @details The names made for the paper give the weights, e.g.
 *      "Fig5Bottom_Fitting0.4-Coverage0.5-Complexity0.1.vg" gives 0.4, 0.5 and 0.1.
 * @param file_name The name of the file (a full path is also accepted).
 * @param data_fitting The weight of the data fitting term read from the name.
 * @param model_coverage The weight of the model coverage term read from the name.
 * @param model_complexity The weight of the model complexity term read from the name.
 * @return true if the name has all the three weights, false otherwise (the three output
 *      values are then not valid).
 */
bool weights_from_name(const std::string &file_name,
                       float &data_fitting, float &model_coverage, float &model_complexity) {
    const std::string keys[3] = {"Fitting", "Coverage", "Complexity"};
    float *values[3] = {&data_fitting, &model_coverage, &model_complexity};
    for (int i = 0; i < 3; ++i) {
        const std::string::size_type pos = file_name.find(keys[i]);
        if (pos == std::string::npos)
            return false;
        try {
            // the number follows the key (e.g., "Fitting0.4-Coverage..." gives 0.4)
            *values[i] = std::stof(file_name.substr(pos + keys[i].size()));
        }
        catch (const std::exception &) {
            return false;
        }
    }
    return true;
}


/**
 * @brief Reconstruct every point cloud (*.vg or *.bvg) of a folder with the one-shot simplification of PolyFit.
 * @details For each input file, this program loads the point cloud, calls reconstruct(), and writes
 *      the result next to the input file with the suffix "_cpp.obj" (e.g., toy_data.bvg gives
 *      toy_data_cpp.obj). It then merges the faces of the same plane with Polygonalizer and
 *      writes the merged model with the suffix "_cpp_polygonalized.obj".
 *      If the name of the input file gives the weights (e.g.,
 *      "Fig5Bottom_Fitting0.4-Coverage0.5-Complexity0.1.vg"), these weights are used. Otherwise the
 *      default weights of reconstruct() are used.
 * @param argc The number of the arguments of the program.
 * @param argv argv[1] is the folder of the input files. The default is the "data" folder of the
 *      repository, so the program also runs on another machine.
 * @return EXIT_SUCCESS if every input file is reconstructed and saved, EXIT_FAILURE otherwise.
 */
int main(int argc, char **argv)
{
    // argc = 2;
    // argv[1] = "/Users/lnan/Downloads/PolyFit_data";
    // the folder with the input point clouds (one *.vg or *.bvg file for each model)
    const std::string data_dir = (argc > 1) ? argv[1] : std::string(POLYFIT_ROOT_DIR) + "/data";
    if (!easy3d::file_system::is_directory(data_dir)) {
        std::cerr << "the folder does not exist: " << data_dir << std::endl;
        return EXIT_FAILURE;
    }

    // collect the input files of the folder (no sub folders)
    std::vector<std::string> entries;
    easy3d::file_system::get_files(data_dir, entries, false);
    std::vector<std::string> input_files;
    for (const auto &name : entries) {
        // get_files() can return a full path or a simple name: accept both
        const std::string ext = easy3d::file_system::extension(name, true);
        if (ext == "vg" || ext == "bvg")
            input_files.push_back(easy3d::file_system::is_absolute_path(name) ? name : data_dir + "/" + name);
    }
    std::sort(input_files.begin(), input_files.end());

    if (input_files.empty()) {
        std::cerr << "no *.vg or *.bvg file in the folder: " << data_dir << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << input_files.size() << " input file(s) in " << data_dir << std::endl;

    int num_failed = 0;
    for (const auto &input_file : input_files) {
        std::cout << "---- " << easy3d::file_system::simple_name(input_file) << std::endl;

        // load the point cloud, whose vertex groups are the planar segments
        auto point_cloud = easy3d::PointCloudIO::load(input_file);
        if (!point_cloud) {
            std::cerr << "failed loading point cloud from file: " << input_file << std::endl;
            ++num_failed;
            continue;
        }
        HypothesisGenerator::build_vertex_groups(point_cloud.get());

        // the weights of the file name if it gives them, the defaults of reconstruct() otherwise
        float data_fitting = 0.0f, model_coverage = 0.0f, model_complexity = 0.0f;
        const bool named_weights = weights_from_name(easy3d::file_system::simple_name(input_file),
                                                     data_fitting, model_coverage, model_complexity);

        easy3d::SurfaceMesh *mesh = nullptr;
        if (named_weights) {
            std::cout << "weights of the file name: " << data_fitting << ", " << model_coverage << ", "
                      << model_complexity << std::endl;
            mesh = reconstruct(point_cloud.get(), LinearProgramSolver::DEFAULT,
                               data_fitting, model_coverage, model_complexity,
                               false);  // no merging: the Polygonalizer is called below
        }
        else {
            std::cout << "default weights of reconstruct()" << std::endl;
            mesh = reconstruct(point_cloud.get(), LinearProgramSolver::DEFAULT,
                               0.43f, 0.27f, 0.3f,
                               false);  // no merging: the Polygonalizer is called below
        }
        // the point cloud is not needed anymore, and it can be released
        point_cloud.reset();

        if (!mesh) {
            std::cerr << "reconstruction failed for file: " << input_file << std::endl;
            ++num_failed;
            continue;
        }
        std::cout << "reconstructed mesh has " << mesh->n_faces() << " faces" << std::endl;

        // save the model next to the input file: <name>_cpp.obj
        const std::string result_file = easy3d::file_system::name_less_extension(input_file) + "_cpp.obj";
        if (easy3d::SurfaceMeshIO::save(result_file, mesh))
            std::cout << "reconstructed model saved to file: " << result_file << std::endl;
        else {
            std::cerr << "failed saving reconstructed model to file: " << result_file << std::endl;
            ++num_failed;
        }

        // merge the faces that lie on the same plane into a single polygonal face
        Polygonalizer polygonalizer(mesh);
        auto merged = polygonalizer.merge();
        if (merged) {
            std::cout << "merged mesh has " << merged->n_faces() << " faces" << std::endl;
            // save the merged model next to the input file: <name>_cpp_polygonalized.obj
            const std::string merged_file = easy3d::file_system::name_less_extension(input_file) + "_cpp_polygonalized.obj";
            if (easy3d::SurfaceMeshIO::save(merged_file, merged))
                std::cout << "merged model saved to file: " << merged_file << std::endl;
            else {
                std::cerr << "failed saving merged model to file: " << merged_file << std::endl;
                ++num_failed;
            }
            delete merged;
        }
        else {
            std::cerr << "merging failed for file: " << input_file << std::endl;
            ++num_failed;
        }
        delete mesh;
    }

    std::cout << "---- done: " << (input_files.size() - num_failed) << " of " << input_files.size()
              << " file(s) reconstructed" << std::endl;
    return (num_failed == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
