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

PolyFit links all its libraries statically. Gurobi, when the build found it, stays a
dynamic library. There is no Qt and no CGAL.

### macOS

```bash
python3 code/PolyFit/deploy/package_polyfit.py \
    --build-dir build --output dist/PolyFit-macos --dmg
```

Result:

```
dist/PolyFit-macos.app     the bundle (runs from any folder)
dist/PolyFit-macos.dmg     the disk image, with the app and a link to /Applications
```

The CI builds one bundle for Apple Silicon and Intel Macs. To make such a bundle on an
Apple Silicon Mac, add `-DCMAKE_OSX_ARCHITECTURES="arm64;x86_64"` to the CMake command.
Without it the bundle runs on Apple Silicon only.

The script reads the libraries with `otool -L`, copies the ones that are not part of
macOS into `Contents/Frameworks`, sets the `@rpath` names and the
`@executable_path/../Frameworks` search path, and signs the app bundle and the copied
libraries. With `--dmg` it also makes the disk image.

Check the bundle:

```bash
otool -L dist/PolyFit-macos.app/Contents/MacOS/PolyFit
codesign --verify --deep --strict --verbose=2 dist/PolyFit-macos.app
open dist/PolyFit-macos.app
```

By default the signature is ad hoc. A downloaded app with an ad hoc signature can
start after the user chooses **Open** from the context menu, but macOS warns that the
developer is not identified.

A downloaded disk image needs a Developer ID signature and notarization. Without
them, macOS 26 rejects the disk image as damaged. After saving notary credentials
with `xcrun notarytool store-credentials` (for example under the profile name
`polyfit-notary`), make a signed and notarized disk image:

```bash
python3 code/PolyFit/deploy/package_polyfit.py \
    --build-dir build --output dist/PolyFit-macos \
    --sign-identity "Developer ID Application: Name (TEAMID)" \
    --dmg --notarize-profile polyfit-notary
```

`--notarize-keychain` names the keychain file when the profile is not in the login
keychain. The script signs the disk image, submits it with `notarytool --wait`, and
staples the ticket.

The CI always makes a disk image. With these repository secrets, it signs the app
with the Developer ID and notarizes the disk image:

- `MACOS_CERTIFICATE`: base64 of the Developer ID Application `.p12` file.
- `MACOS_CERTIFICATE_PASSWORD`: password of that `.p12` file.
- `MACOS_KEYCHAIN_PASSWORD`: password for the temporary CI keychain (optional).
- `MACOS_NOTARY_KEY`: base64 of the App Store Connect API `.p8` key.
- `MACOS_NOTARY_KEY_ID`: id of that API key.
- `MACOS_NOTARY_ISSUER_ID`: issuer id of the API key (set it for a team key).

Without these secrets, CI uploads a disk image with the ad-hoc signed app. macOS 26
may reject that downloaded disk image as damaged. Add the secrets to publish an image
that opens without this warning.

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
| `--sign-identity` | macOS: code signing identity. Default: ad hoc (`-`). |
| `--notarize-profile` | macOS: `notarytool` keychain profile for the disk image. |
| `--notarize-keychain` | macOS: keychain file that holds the notary profile. |


## 2. The Python module

### Build

The bindings are off by default. Add `-DPOLYFIT_BUILD_PYTHON_BINDINGS=ON` to build
them. The CI of PolyFit turns them on.

You need Python for the build; pybind11 is part of `code/3rd_party`, so install
nothing more:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPOLYFIT_BUILD_PYTHON_BINDINGS=ON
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
        *.dylib / *.so / *.dll  runtime libraries, if any (e.g. Gurobi)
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
