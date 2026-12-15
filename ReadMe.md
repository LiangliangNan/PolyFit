<p align="right">
    <b> <img src="https://img.shields.io/badge/Supported%20Platforms-Windows%20%7C%20macOS%20%7C%20Linux-green" title="Supported Platforms"/> </b> <br>
    <b> <img src="https://img.shields.io/badge/license-GPL-blue" title="license-GPL"/> </b> <br> <br>
</p>


# Polygonal surface reconstruction from point clouds 
(implemented in C++ with Python bindings)



![](images/polyfit.png)
<p align="center">PolyFit reconstruction pipeline</p>

PolyFit implements the hypothesis-and-selection-based surface reconstruction method described in the following [paper](https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html):
```
Liangliang Nan and Peter Wonka. 
PolyFit: Polygonal Surface Reconstruction from Point Clouds. 
ICCV 2017.
```

---

### Obtaining PolyFit
Prebuilt executable files and Python bindings (for **macOS**, **Linux**, and **Windows**) are available [here](https://github.com/LiangliangNan/PolyFit/releases). 
The CI (see [.github/workflows/cmake-build.yml](./.github/workflows/cmake-build.yml)) also builds and packages the application 
on the three platforms at every push; the packages are in the artifacts of the workflow run.
The changes of this version and of the earlier ones are listed in [docs/changes.txt](./docs/changes.txt).
  
You can also build PolyFit from the source code (Python users see [here](./code/python/README.md)):
   
* Clone the repository or download the [source code](https://github.com/LiangliangNan/PolyFit).
* Dependencies
  - All source code is included. You need a C++14 compiler and CMake (3.12 or newer).
  - On Linux the OpenGL and X11 development headers are needed, because GLFW is built from the source:
    `sudo apt-get install build-essential cmake ninja-build libgl1-mesa-dev mesa-common-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev`.
    Add `patchelf` if you want to package the application. Python development files are needed for the Python bindings.
   
* Build PolyFit

  The Python bindings and the tests are off by default. Add `-DPOLYFIT_BUILD_PYTHON_BINDINGS=ON` or `-DPOLYFIT_BUILD_TESTS=ON` to the configure command to build them.

  There are many options to build PolyFit. Choose one of the following (not an exhaustive list):

  - Option 1 (purely on the command line): Use CMake to configure the project and then build it.
    - On Linux or macOS
        ```
        $ cd PolyFit
        $ cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
        $ cmake --build build --parallel
        ```
    - On Windows with Microsoft Visual Studio
        ```
        $ cd PolyFit
        $ cmake -S . -B build -G "Visual Studio 17 2022" -A x64
        $ cmake --build build --config Release --parallel
        ```

    The programs are in `build/bin`: `PolyFit` on Linux, `PolyFit.exe` on Windows, and `PolyFit.app` on macOS. The libraries and the Python package are in `build/lib`.
  
  - Option 2: Use any IDE that can directly handle CMakeLists files to open the `CMakeLists.txt` in the **root** directory of 
  PolyFit. Then you should have obtained a usable project and just build it. I recommend using 
[CLion](https://www.jetbrains.com/clion/). For Windows users: your IDE must be set for `x64`.
  
  - Option 3: Use CMake-Gui to generate project files for your favorite IDE. Then load the project to your IDE and build it. For Windows users: your IDE must be set for `x64`.
  
  Don't have any experience with C/C++ programming? Have a look at [How to build PolyFit step by step](./docs/How_to_build.md).
  
---

### Run PolyFit
This repository includes the following programs:
- the **PolyFit** application in [code/PolyFit](./code/PolyFit). Start it with `PolyFit [input_file]` to open a file at start, or use the **Open** button. It opens point clouds with planar segments in `.vg` or `.bvg` format and meshes in `.obj` format. You can also drop a file on the window.
  - The toolbar has Open, Snapshot, Save, the solver list, Refine, Hypothesis, Confidences, Optimization and About. The side panel has the weights, the display settings and the log. The status bar shows the number of points, candidate faces and final faces, and the progress.
  - `Ctrl+O` opens a file and `Ctrl+S` saves the reconstruction. In the scene, the left mouse button orbits, the right mouse button pans and the wheel zooms.
  - **Save reconstruction** merges the faces on each plane into one polygon and writes an `.obj` file. **Save candidate faces** writes the candidate faces to an `.obj` file. **Snapshot** writes an image of the scene as `.png` or `.bmp`. The messages are shown in the log panel and written to `PolyFit.log` in the working directory.
- two command-line examples in C++ in [code/Examples](./code/Examples): `Example_1_reconstruction_oneshot` runs the whole reconstruction with one call, and `Example_2_reconstruction_with_intermediate_steps` runs the steps one by one. Each takes optional `[input_file] [output_file]` arguments. Without arguments they use `data/toy_data.bvg` and `data/toy_data-result.obj`.
- the Python bindings and two Python examples in [code/python](./code/python). See [code/python/README.md](./code/python/README.md) for the Python API and the examples.

With `-DPOLYFIT_BUILD_TESTS=ON`, CMake also builds the C++ test `test`. The CI runs it and the Python test `code/tests/test.py`.

<p align="center"> 
     <img src="images/gui.png" width="600"> 
</p>


---

### Data
The repository includes two small example files in the `data` folder: `toy_data.bvg` and `sphere.bvg`. More test data can be downloaded from the [project page](https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html).

More information about the data (e.g., data format) is available [here](./data/ReadMe-data.md).

**Plane extraction**. Incorporating plane extraction adds an unnecessary dependency on more third-party libraries (e.g., [RANSAC](http://cg.cs.uni-bonn.de/en/publications/paper-details/schnabel-2007-efficient/)). Besides, it has some randomness (due to the nature of RANSAC) and the data quality can vary a lot (it should be fine if some regions of the planes are missing). So I isolated this part from this demo version and you're expected to provide the planar segments as input. 

You can use [Easy3D's Mapple](https://github.com/LiangliangNan/Easy3D/releases) to extract planes from point clouds. 
After you load the point cloud to Mapple, go to the menu 'Process' -> 'Point Cloud' -> 'Extract primitives (RANSAC)...', select "Plane" as the target primitive type,
tune the parameters if needed, and then click the 'Apply' button. Then the extracted planar primitives will be visualized with each primitive randomly colored.
You can save the extracted planes into a file in 'bvg' (**B**inary **V**ertex **G**roup) format. The ASCII 'vg' format also works but is slower. 
Please note, PolyFit assumes that the model is closed and all necessary planes are provided. 

---

### About the solvers
Three solvers are provided in PolyFit: HiGHS and SCIP (both with their source code in `code/3rd_party`) and Gurobi.
**HiGHS and SCIP always work**: they need no license and no installation, so the packages built by the CI use HiGHS.
HiGHS is the faster of the two on the test models, so it is the solver of the start.
Gurobi is faster and more reliable, and it is found automatically when it is installed.
When Gurobi is installed and its license of the machine is valid, the application starts with Gurobi.
Without Gurobi, or without a valid license, it uses HiGHS. If Gurobi is requested but cannot be used, the log says why.
In the code, `LinearProgramSolver::DEFAULT` asks for that choice: Gurobi when it is available, and HiGHS otherwise. The examples and the tests use this default.
To use Gurobi, install it and obtain a license (free for academic use) from
[here](https://www.gurobi.com/downloads/end-user-license-agreement-academic/). You may also need to modify the path(s)
to Gurobi in [FindGUROBI.cmake](./code/cmake/FindGUROBI.cmake), so that CMake can find Gurobi. When the build finds
Gurobi and its license is valid, the GUI adds it to the solver menu.
The GLPK and lp_solve solvers (only available in previous PolyFit distributions and not built in this version) can only manage to solve small problems.
They are too slow (and thus may not guarantee to succeed). For example, for the data "Fig1", Gurobi takes only 0.02 seconds, while lp_solve takes 15 minutes. 

**Note for Linux users:** You may have to build the Gurobi library (`libgurobi_c++.a`) because the prebuilt one in the original package might NOT be compatible with your compiler. To do so, go to `src/build` and run `make`. Then replace the original `libgurobi_c++.a` (in the `lib` directory) with your generated file.
      
### About the timing
The application shows the progress and log messages while it runs. Thus, running times can be slightly longer than those reported in our paper.


---

### Citation
If you use the code/program (or part) of PolyFit in scientific work, please cite our paper:

```bibtex
@inproceedings{nan2017polyfit,
  title={PolyFit: Polygonal surface reconstruction from point clouds},
  author={Nan, Liangliang and Wonka, Peter},
  booktitle={Proceedings of the IEEE International Conference on Computer Vision},
  pages={2353--2361},
  year={2017}
}
```

---

### License
This program is free software; you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation; either version 3 of the License, or (at your option) any later version. The full text of the license can be found in the accompanying LICENSE file.

---

Should you have any questions, comments, or suggestions, please contact me at: 
liangliang.nan@gmail.com

**_Liangliang Nan_**

https://3d.bk.tudelft.nl/liangliang/

December 2026

Copyright (C) 2017 - 2026
