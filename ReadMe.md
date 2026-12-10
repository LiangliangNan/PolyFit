<p align="right">
    <b> <img src="https://img.shields.io/badge/Supported%20Platforms-Windows%20%7C%20macOS%20%7C%20Linux-green" title="Supported Platforms"/> </b> <br>
    <b> <img src="https://img.shields.io/badge/license-GPL-blue" title="license-GPL"/> </b> <br> <br>
</p>


# Polygonal surface reconstruction from point clouds 
(implemented in C++ with Python bindings)



![](./images/polyfit.png)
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
  - A C++ compiler and CMake (3.12 or newer). All other libraries are part of the source code (see `code/3rd_party`).
  - On Linux the OpenGL and X11 development headers are needed, because GLFW is built from the source:
    `sudo apt-get install build-essential cmake libgl1-mesa-dev mesa-common-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev`.
   
* Build PolyFit

  There are many options to build PolyFit. Choose one of the following (not an exhaustive list):

  - Option 1 (purely on the command line): Use CMake to generate Makefiles and then `make` (on Linux/macOS) or `nmake` (on Windows with Microsoft 
  Visual Studio). 
    - On Linux or macOS
        ```
        $ cd PolyFit
        $ mkdir Release
        $ cd Release
        $ cmake -DCMAKE_BUILD_TYPE=Release ..
        $ make
        ```
    - On Windows with Microsoft Visual Studio, use the `x64 Native Tools Command Prompt for VS 20XX` (don't use the x86 one), then
        ```
        $ cd PolyFit
        $ mkdir Release
        $ cd Release
        $ cmake -G "NMake Makefiles" -DCMAKE_BUILD_TYPE=Release ..
        $ nmake
        ```
  
  - Option 2: Use any IDE that can directly handle CMakeLists files to open the `CMakeLists.txt` in the **root** directory of 
  PolyFit. Then you should have obtained a usable project and just build it. I recommend using 
[CLion](https://www.jetbrains.com/clion/). For Windows users: your IDE must be set for `x64`.
  
  - Option 3: Use CMake-Gui to generate project files for your favorite IDE. Then load the project to your IDE and build it. For Windows users: your IDE must be set for `x64`.
  
  Don't have any experience with C/C++ programming? Have a look at [How to build PolyFit step by step](./docs/How_to_build.md).

* Package PolyFit

  [code/PolyFit/deploy/package_polyfit.py](./code/PolyFit/deploy/package_polyfit.py) copies the built application, the
  libraries it loads and its resources into a package that runs without the build tree. The system libraries stay out.
  - macOS: an `.app` bundle, plus a `.dmg` with an `/Applications` link when you add `--dmg`.
  - The details for the three platforms and for the Python module are in
    [How to deploy PolyFit](./docs/How_to_deploy.md).
  - Linux: a folder with the executable, `lib/` and `resources/`. `patchelf` sets the library search path.
  - Windows: a folder with the executable, the DLLs of the build, the Visual C++ runtime (`msvcp140.dll`,
    `vcruntime140.dll`, ...) and `resources/`. The package starts on a machine that never installed the Microsoft Visual
    C++ Redistributable. Windows 10 or newer is needed, because the Universal CRT is part of the system.

  ```
  $ python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-linux
  $ python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-macos --dmg
  $ python code/PolyFit/deploy/package_polyfit.py --build-dir build --config Release --output dist/PolyFit-windows
  ```
  
---

### Run PolyFit
This repository includes the following executable programs:
- [two command-line examples in C++](./code/Examples);
- [two examples in Python](./code/python/Examples);
- [a GUI demo](./code/PolyFit), which provides a user interface with a few buttons and screen hints. 

<p align="center"> 
     <img src="./images/gui.png" width="600"> 
</p>


---

### Data
Some test data can be downloaded from the [project page](https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html).

More information about the data (e.g., data format) is available [here](./data/ReadMe-data.md).

**Plane extraction**. Incorporating plane extraction adds an unnecessary dependency on more third-party libraries (e.g., [RANSAC](http://cg.cs.uni-bonn.de/en/publications/paper-details/schnabel-2007-efficient/)). Besides, it has some randomness (due to the nature of RANSAC) and the data quality can vary a lot (it should be fine if some regions of the planes are missing). So I isolated this part from this demo version and you're expected to provide the planar segments as input. 

You can use [Easy3D's Mapple](https://github.com/LiangliangNan/Easy3D/releases) to extract planes from point clouds. 
After you load the point cloud to Mapple, go to the menu 'Point Cloud' -> 'RANSAC primitive extraction', select "Plane" as the target primitive type, 
tune the parameters (if needed), and then click the "Extract" button. Then the extracted planar primitives will be visualized with each primitive randomly colored. 
You can save the extracted planes into a file in 'bvg' (**B**inary **V**ertex **G**roup) format. The ASCII 'vg' format also works but is slower. 
Please note, PolyFit assumes that the model is closed and all necessary planes are provided. 

---

### About the solvers
Two solvers are provided in PolyFit: SCIP (with its source code in `code/3rd_party`) and Gurobi.
**SCIP always works**: it needs no license and no installation, so the packages built by the CI use it.
Gurobi is faster and more reliable, and it is found automatically when it is installed.
When Gurobi is installed and its license of the machine is valid, the application starts with Gurobi.
Without Gurobi, or without a valid license, it starts with SCIP, and the log says why Gurobi cannot be used.
In the code, `LinearProgramSolver::DEFAULT` asks for that choice: Gurobi when it is available, and SCIP otherwise.
To use Gurobi, install it and obtain a license (free for academic use) from
[here](https://www.gurobi.com/downloads/end-user-license-agreement-academic/). You may also need to modify the path(s)
to Gurobi in [FindGUROBI.cmake](./code/cmake/FindGUROBI.cmake), so that CMake can find Gurobi. When the build finds
Gurobi and its license is valid, the GUI adds it to the solver menu. The examples and the tests name their
solver in the code.
The GLPK and lp_solve solvers (only available in previous PolyFit distributions) can only manage to solve small problems. 
They are too slow (and thus may not guarantee to succeed). For example, for the data "Fig1", Gurobi takes only 0.02 seconds, while lp_solve takes 15 minutes. 

**Note for Linux users:** You may have to build the Gurobi library (`libgurobi_c++.a`) because the prebuilt one in the original package might NOT be compatible with your compiler. To do so, go to `src/build` and run `make`. Then replace the original `libgurobi_c++.a` (in the `lib` directory) with your generated file.
      
### About the timing
This demo implementation incorporates a progress logger in the user interface. Thus, running times should be (slightly) longer than those reported in our paper.  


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
