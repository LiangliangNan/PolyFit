This is a step by step "How To" for those who have no experience with C/C++ programming to build the software.

NOTE: There are usually many options to set up a development environment on each operating system. What proposed here is not the only option, but I try to minimize your effort. Besides, you may skip some of the steps if they have been properly set up already.

PolyFit needs no Qt and no CGAL. The user interface is built on Easy3D, GLFW and ImGui, and the geometry comes from Easy3D and from the code in `code/method`. All the libraries that PolyFit needs are part of the source code (see `code/3rd_party`).


**Step #1. Install a C/C++ compiler and necessary tools.** Some compilers can be installed separately, but some compilers do come along with an IDE (Integrated Development Environment). We install the commonly used IDE if available on your operating system.

 - For Windows user, install [Microsoft Visual Studio](https://visualstudio.microsoft.com/) (NOT Visual Studio Code).
 
 - For Mac users, install XCode from the Apple's App Store.

 - For Linux users, install C/C++ compiler and related tools through a few commands
     - If you are using Fedora, Red Hat, CentOS, or Scientific Linux, etc., use the following yum command:
     
       `yum groupinstall 'Development Tools'`
       
     - If you are using Debian, Ubuntu, and their variants, run the following `apt-get` commands one by one:
     
       `sudo apt-get update`
     
       `sudo apt-get install build-essential cmake ninja-build libgl1-mesa-dev mesa-common-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev`

     The X11 and OpenGL development files are needed because GLFW is built from the source code. Add `patchelf` if you want to package the application.

**Step #2. Build the software.** Choose **ONE** of the following (or whatever you are familiar with):

 - Option 1: Use any IDE that can directly handle CMakeLists files to open the `CMakeLists.txt` in the root directory of the software. Then you should have obtained a usable project and just build. I recommend using [CLion](https://www.jetbrains.com/clion/).

 - Option 2: Use CMake to generate project files for your IDE. Then load the project to your IDE and build. 
  
 - Option 3: Use CMake to generate Makefiles and then `make` (on Linux/macOS) or `nmake`(on Windows with Microsoft Visual Studio).

    On Linux or macOS:
    ```
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --parallel
    ```
    On Windows with Microsoft Visual Studio:
    ```
    cmake -S . -B build -G "Visual Studio 17 2022" -A x64
    cmake --build build --config Release --parallel
    ```

    The applications are then in `build/bin`: `PolyFit.app` on macOS and `PolyFit` (`PolyFit.exe` on Windows) elsewhere. The programs use SCIP, which is part of the source code. If Gurobi is installed, CMake finds it and the programs can use it too. The Python bindings and the tests are off by default. Add `-DPOLYFIT_BUILD_PYTHON_BINDINGS=ON` or `-DPOLYFIT_BUILD_TESTS=ON` to the first command to build them.

**Step #3. Package the application (optional).** `code/PolyFit/deploy/package_polyfit.py` copies the application, the libraries it loads and its resources into a folder that runs without the build tree. See [How to deploy](./How_to_deploy.md) for the command of your platform.

For more details, see [How to Build a CMake-Based Project](https://preshing.com/20170511/how-to-build-a-cmake-based-project/).
