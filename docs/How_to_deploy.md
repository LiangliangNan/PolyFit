# How to deploy PolyFit

PolyFit has two parts to deploy:

- the **application**, a window program, for macOS, Linux and Windows;
- the **Python module**, `polyfit`, which holds the reconstruction functions.

A build folder does not run on another machine as it is. The commands below make a
package that runs without the build tree, or a module that Python can import.

All the commands start in the root folder of the repository. Do the build first
(see [How to build](./How_to_build.md)).


## 1. The application

`code/PolyFit/deploy/package_polyfit.py` copies the program, the libraries it loads
and its `resources` folder into a package. The script reads the platform of the host,
so use the command of your platform.

PolyFit links two libraries dynamically: `libmethod` and `libsolver` (and Gurobi,
when the build found it). Everything else, including SCIP, is static. There is no Qt
and no CGAL.

### macOS

```bash
python3 code/PolyFit/deploy/package_polyfit.py \
    --build-dir build --output dist/PolyFit-macos --dmg
```

Result:

```
dist/PolyFit-macos.app     the bundle (runs from any folder)
dist/PolyFit-macos.dmg     the disk image, with a link to /Applications
```

The CI builds one bundle for Apple Silicon and Intel Macs. To make such a bundle on an
Apple Silicon Mac, add `-DCMAKE_OSX_ARCHITECTURES="arm64;x86_64"` to the CMake command.
Without it the bundle runs on Apple Silicon only.

The script reads the libraries with `otool -L`, copies the ones that are not part of
macOS into `Contents/Frameworks`, sets the `@rpath` names and the
`@executable_path/../Frameworks` search path, and signs the result ad hoc. With
`--dmg` it also makes the disk image.

Check the bundle:

```bash
otool -L dist/PolyFit-macos.app/Contents/MacOS/PolyFit
open dist/PolyFit-macos.app
```

The ad hoc signature is not a Developer ID. macOS asks the user to confirm the first
start of an app that came from the internet. To give PolyFit to many users, sign it
with a Developer ID and notarize the image.

### Linux

```bash
python3 code/PolyFit/deploy/package_polyfit.py \
    --build-dir build --output dist/PolyFit-linux
```

Result: the folder `dist/PolyFit-linux` with the program, `lib/` and `resources/`.

The script reads the libraries with `ldd` and copies the ones that are not part of
the system. It sets the search path of the copied libraries with
`patchelf --set-rpath`, so install `patchelf` first.

Check the package:

```bash
dist/PolyFit-linux/PolyFit data/toy_data.bvg
```

### Windows

```bash
python code/PolyFit/deploy/package_polyfit.py \
    --build-dir build --config Release --output dist/PolyFit-windows
```

Result: the folder `dist/PolyFit-windows` with `PolyFit.exe`, the DLLs of the build,
the Visual C++ runtime (`msvcp140.dll`, `vcruntime140.dll`, ...) and `resources/`.

`--config` names the configuration folder of the Visual Studio build. The package
starts on a machine that never installed the Microsoft Visual C++ Redistributable.
Windows 10 or newer is needed, because the Universal CRT is part of the system.

### Options of the script

| Option | Meaning |
|---|---|
| `--build-dir` | The CMake build folder. Required. |
| `--output` | The output folder. On macOS it gets the suffix `.app` when it has none. Required. |
| `--config` | The configuration folder of a Visual Studio build. Default: `Release`. |
| `--dmg` | Also make a disk image. macOS only. |


## 2. The Python module

### Build

The bindings are built with the application by default. The option
`-DPOLYFIT_BUILD_PYTHON_BINDINGS=OFF` turns them off; the CI of PolyFit builds the
applications only.

You need Python for the build; pybind11 is part of `code/3rd_party`, so install
nothing more:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

CMake finds the Python interpreter and builds the module `PyPolyFit`. A CMake
function then copies the module and its runtime libraries into a package folder,
`build/lib/python`, and writes its `__init__.py`:

```
build/lib/python/
    pyproject.toml            the description of the Python package
    README.md
    polyfit/
        __init__.py           imports PyPolyFit
        PyPolyFit.so          the module (.pyd on Windows)
        libmethod.* ...       the libraries of PolyFit and their dependencies
        LICENSE
```

The script `code/python/deploy.py` copies the libraries. It uses `otool` on macOS,
`ldd` and `patchelf` on Linux, and `dumpbin` on Windows.

### Use the module from the build folder

Point Python to the folder and run an example:

```bash
PYTHONPATH=build/lib/python python3 code/python/Examples/Example_1_reconstruction_oneshot.py
```

On Windows, set the variable first:

```
set PYTHONPATH=build\lib\python
python code\python\Examples\Example_1_reconstruction_oneshot.py
```

### Install the module

Install the package into your Python:

```bash
pip install build/lib/python
```

Or make a wheel, so that other machines install it without a build:

```bash
pip install build
cd build/lib/python
python -m build
pip install dist/polyfit-1.7.0-py3-none-any.whl   # use the name of your wheel
```

Check the installation:

```bash
pip show polyfit
python -c "import polyfit; print(polyfit.__name__)"
```

### Notes

- Use the same Python for the build and for the run. CMake records the interpreter
  of the build.
- The wheel does not contain the Gurobi library: Gurobi needs a licence. The module
  uses the Gurobi of the machine when there is one, and HiGHS otherwise. HiGHS is part
  of the source code.
- The examples of the module are in `code/python/Examples`.
