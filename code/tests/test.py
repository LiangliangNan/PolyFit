# ------------------------------------------------------------------
# Copyright (C) 2025 Liangliang Nan <liangliang.nan@gmail.com>
# https://3d.bk.tudelft.nl/liangliang/
#
# This file is part of PolyFit. If it is useful in your research/work,
# I would be grateful if you show your appreciation by citing it:
#
#     Liangliang Nan and Peter Wonka.
#     PolyFit: Polygonal Surface Reconstruction from Point Clouds.
#     ICCV 2017.
# ------------------------------------------------------------------


"""
This is the Python version of test.cpp. It runs the Python bindings of
reconstruct() and of the Polygonalizer on every point cloud of a folder.

For each input file (*.vg or *.bvg), the script loads the point cloud, calls
polyfit.reconstruct(), and saves the result next to the input file with the
suffix "_python.obj". It then merges the faces of the same plane with
polyfit.Polygonalizer and saves the merged model with the suffix
"_python_polygonalized.obj".

If the name of the input file gives the weights (e.g.,
"Fig5Bottom_Fitting0.4-Coverage0.5-Complexity0.1.vg"), these weights are used.
Otherwise the default weights of reconstruct() are used.
"""

import os
import sys


# the folder of the repository (the parent of the "code" folder)
_repo_dir = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

# The Python bindings of the build folder. Set POLYFIT_PYTHON_DIR to use another build.
_build_dir = os.environ.get(
    "POLYFIT_PYTHON_DIR",
    os.path.join(_repo_dir, "cmake-build-release", "lib", "python"),
)
sys.path.insert(0, _build_dir)

import polyfit


def weights_from_name(file_name):
    """
    Reads the weights of the three objective terms from the name of a file.

    The names made for the paper give the weights, e.g.
    "Fig5Bottom_Fitting0.4-Coverage0.5-Complexity0.1.vg" gives (0.4, 0.5, 0.1).

    :param file_name: The name of the file (a full path is also accepted).
    :return: The three weights (data fitting, model coverage, model complexity), or
        None if the name does not give them.
    """
    values = []
    for key in ("Fitting", "Coverage", "Complexity"):
        pos = file_name.find(key)
        if pos < 0:
            return None
        # the number follows the key (e.g., "Fitting0.4-Coverage..." gives 0.4)
        text = file_name[pos + len(key):]
        number = ""
        for char in text:
            if char.isdigit() or (char == "." and "." not in number):
                number += char
            else:
                break
        try:
            values.append(float(number))
        except ValueError:
            return None
    return tuple(values)


def main():
    # the folder with the input point clouds (one *.vg or *.bvg file for each model).
    # The default is the "data" folder of the repository, so the script also runs on another machine.
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(_repo_dir, "data")
    if not os.path.isdir(data_dir):
        print(f"the folder does not exist: {data_dir}", file=sys.stderr)
        return 1

    # collect the input files of the folder (no sub folders)
    input_files = sorted(
        os.path.join(data_dir, name)
        for name in os.listdir(data_dir)
        if os.path.splitext(name)[1].lower() in (".vg", ".bvg")
    )
    if not input_files:
        print(f"no *.vg or *.bvg file in the folder: {data_dir}", file=sys.stderr)
        return 1
    print(f"{len(input_files)} input file(s) in {data_dir}")

    num_failed = 0
    for input_file in input_files:
        name = os.path.basename(input_file)
        print(f"---- {name}")

        # load the point cloud, whose vertex groups are the planar segments
        point_cloud = polyfit.read_point_set(input_file)
        if not point_cloud:
            print(f"failed loading point cloud from file: {input_file}", file=sys.stderr)
            num_failed += 1
            continue

        # the weights of the file name if it gives them, the defaults of reconstruct() otherwise
        weights = weights_from_name(name)
        if weights:
            print(f"weights of the file name: {weights[0]}, {weights[1]}, {weights[2]}")
            mesh = polyfit.reconstruct(point_cloud, polyfit.DEFAULT, *weights, polygonalize=False)
        else:
            print("default weights of reconstruct()")
            mesh = polyfit.reconstruct(point_cloud, polyfit.DEFAULT, polygonalize=False)

        if not mesh:
            print(f"reconstruction failed for file: {input_file}", file=sys.stderr)
            num_failed += 1
            continue
        print(f"reconstructed mesh has {mesh.size_of_facets()} faces")

        # save the model next to the input file: <name>_python.obj
        base_name = os.path.splitext(input_file)[0]
        result_file = base_name + "_python.obj"
        if polyfit.save_mesh(result_file, mesh):
            print(f"reconstructed model saved to file: {result_file}")
        else:
            print(f"failed saving reconstructed model to file: {result_file}", file=sys.stderr)
            num_failed += 1

        # merge the faces that lie on the same plane into a single polygonal face
        merged = polyfit.Polygonalizer(mesh).merge()
        if not merged:
            print(f"merging failed for file: {input_file}", file=sys.stderr)
            num_failed += 1
            continue
        print(f"merged mesh has {merged.size_of_facets()} faces")

        # save the merged model next to the input file: <name>_python_polygonalized.obj
        merged_file = base_name + "_python_polygonalized.obj"
        if polyfit.save_mesh(merged_file, merged):
            print(f"merged model saved to file: {merged_file}")
        else:
            print(f"failed saving merged model to file: {merged_file}", file=sys.stderr)
            num_failed += 1

    print(f"---- done: {len(input_files) - num_failed} of {len(input_files)} file(s) reconstructed")
    return 0 if num_failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
