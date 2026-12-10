#!/usr/bin/env python3
"""
Package a built PolyFit application with the files it needs to run.

Layouts:
  Linux/Windows (portable directory):
    <output>/
      PolyFit(.exe)
      lib/                 (Linux: libmethod, libsolver and their libraries)
      *.dll                (Windows: the DLLs of the build and the C runtime)
      resources/           (shaders/ and icons/; the app loads them from here)

  macOS (.app bundle, plus a .dmg when --dmg is given):
    <output>.app/Contents/
      Info.plist, Resources/PolyFit.icns, MacOS/PolyFit, MacOS/resources/
      Frameworks/          (dependencies of the executable)

PolyFit links two libraries dynamically: libmethod and libsolver (plus Gurobi when
the build found it). Everything else, including SCIP, is static. On Linux and macOS
the script follows otool/ldd from the executable and copies the libraries that are
not part of the system. On Windows it copies the DLLs of the build and the Visual
C++ runtime, so the package starts on a machine without the redistributable.

Usage examples (run from the repository root; the platform is detected from the
host, so each command works on the platform it names):

  # macOS: PolyFit.app plus a drag-to-install .dmg
  python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-macos --dmg

  # Linux: portable directory with lib/ and resources/
  python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-linux

  # Windows: --config selects the folder of the Visual Studio build
  python code/PolyFit/deploy/package_polyfit.py --build-dir build --config Release --output dist/PolyFit-windows
"""
from __future__ import annotations

import argparse
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


APP_NAME = "PolyFit"

# System libraries stay out of the package: the loader of every Linux machine has
# them. Everything else that the executable needs is copied.
LINUX_SYSTEM_DIRS = ("/lib/", "/lib64/", "/usr/lib/", "/usr/lib64/", "/usr/local/lib/")

# The C runtime of a Release build made with Visual Studio. Microsoft allows these
# files to be copied into the program folder, which is what the Visual C++
# Redistributable installs system-wide. The debug variants (*d.dll) are never
# redistributed. The Universal CRT (ucrtbase.dll, api-ms-win-crt-*) is part of
# Windows 10 and newer.
WINDOWS_CRT_DLLS = ("msvcp140.dll", "msvcp140_1.dll", "msvcp140_2.dll",
                    "vcruntime140.dll", "vcruntime140_1.dll",
                    "concrt140.dll", "vccorlib140.dll")


def run(cmd: list[str], *, check: bool = True) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, text=True, capture_output=True, check=check)


def copy_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst, follow_symlinks=True)


def copy_tree(src: Path, dst: Path) -> None:
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst, symlinks=True)


def human_size(num_bytes: int) -> str:
    return f"{num_bytes / (1024 * 1024):.1f} MiB"


def report(files: dict[str, Path], tail: str) -> None:
    """Print how much was bundled; *tail* says what stayed out."""
    total = sum(path.lstat().st_size for path in files.values())
    print(f"Bundled {len(files)} {'library' if len(files) == 1 else 'libraries'} "
          f"({human_size(total)}); {tail}.")


def linux_bundle(exe: Path, lib_dir: Path, search_dirs: list[Path]) -> None:
    """Copy the libraries that *exe* loads and that are not part of the system."""
    bundled: dict[str, Path] = {}
    queue: list[Path] = [exe]
    while queue:
        current = queue.pop(0)
        for line in run(["ldd", str(current)], check=False).stdout.splitlines():
            if "=>" not in line:
                continue
            name, _, fields = line.partition("=>")
            fields = fields.strip()
            if fields.startswith("not found"):
                raise SystemExit(f"{name.strip()} is missing (needed by {current.name})")
            dep = fields.split(" ", 1)[0].strip()
            base = os.path.basename(dep)
            if not dep.startswith("/") or dep.startswith(LINUX_SYSTEM_DIRS) or base in bundled:
                continue
            target = lib_dir / base
            copy_file(Path(dep), target)
            bundled[base] = target
            queue.append(target)

    if shutil.which("patchelf") is None:
        raise SystemExit("patchelf is required to set the library path "
                         "(install it with `sudo apt-get install patchelf`)")
    for rpath, target in [(f"$ORIGIN/{lib_dir.name}", exe)] + \
            [("$ORIGIN", lib) for lib in sorted(bundled.values())]:
        res = run(["patchelf", "--set-rpath", rpath, str(target)], check=False)
        if res.returncode != 0:
            raise SystemExit(f"patchelf failed on {target}: {res.stderr.strip()}")

    report(bundled, "the rest are system libraries")


def macos_bundle(exe: Path, lib_dir: Path, search_dirs: list[Path]) -> None:
    """Copy the dylibs that *exe* loads and that are not part of macOS."""
    def install_name_tool(*args: str) -> None:
        res = run(["install_name_tool", *args], check=False)
        if res.returncode != 0:
            raise SystemExit(f"install_name_tool failed: {res.stderr.strip()}")

    def rpaths(path: Path) -> set[str]:
        result = set()
        lines = run(["otool", "-l", str(path)], check=False).stdout.splitlines()
        for i, line in enumerate(lines):
            if "cmd LC_RPATH" in line and i + 2 < len(lines):
                entry = lines[i + 2].strip()
                if entry.startswith("path "):
                    result.add(entry[len("path "):].split(" (offset")[0].strip())
        return result

    def codesign(path: Path) -> None:
        """Ad-hoc sign one Mach-O file.

        codesign treats the executable of an .app bundle as the bundle itself, so signing
        it in place seals the bundle around its files. Signing an identical copy outside
        the bundle signs the same bytes without sealing anything.
        """
        with tempfile.TemporaryDirectory(prefix="polyfit-codesign-") as tmp:
            target = path
            if path == exe:
                target = Path(tmp) / path.name
                shutil.copy2(path, target)
            res = run(["codesign", "--force", "--sign", "-", str(target)], check=False)
            if res.returncode != 0:
                raise SystemExit(f"failed to ad-hoc sign {path.name}: {res.stderr.strip()}")
            if target != path:
                shutil.copy2(target, path)

    bundled: dict[str, Path] = {}
    queue: list[Path] = [exe]
    while queue:
        current = queue.pop(0)
        for line in run(["otool", "-L", str(current)], check=False).stdout.splitlines()[1:]:
            dep = line.strip().split(" ", 1)[0].strip()
            if not dep or dep.startswith(("/usr/lib/", "/System/")) or os.path.basename(dep) == current.name:
                continue
            base = os.path.basename(dep)
            if base not in bundled:
                source = Path(dep) if dep.startswith("/") else None
                if source is None:
                    for directory in (lib_dir, *search_dirs):
                        if (directory / base).exists():
                            source = directory / base
                            break
                if source is None:
                    raise SystemExit(f"{base} is missing (needed by {current.name})")
                target = lib_dir / base
                copy_file(source, target)
                target.chmod(target.stat().st_mode | 0o755)
                install_name_tool("-id", f"@rpath/{base}", str(target))
                bundled[base] = target
                queue.append(target)
            if dep != f"@rpath/{base}":
                install_name_tool("-change", dep, f"@rpath/{base}", str(current))

    # The executable finds the libraries in Contents/Frameworks, each library next to itself.
    for target, rpath in [(exe, f"@executable_path/../{lib_dir.name}")] + \
            [(lib, "@loader_path") for lib in bundled.values()]:
        if rpath not in rpaths(target):
            install_name_tool("-add_rpath", rpath, str(target))
    for lib in bundled.values():
        codesign(lib)
    codesign(exe)

    report(bundled, "the rest are system frameworks")


def windows_crt_dir() -> Path | None:
    """Folder that holds the Visual C++ runtime DLLs, or None."""
    candidates: list[Path] = []
    env = os.environ.get("VCToolsRedistDir")
    if env:
        candidates.append(Path(env))
        candidates.extend(sorted(Path(env).glob("x64/Microsoft.VC*.CRT")))
    for root in (Path(os.environ.get("ProgramFiles", r"C:\Program Files")),
                 Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)"))):
        for redex in sorted(root.glob("Microsoft Visual Studio/*/*/VC/Redist/MSVC"), reverse=True):
            candidates.extend(sorted(redex.glob("*/x64/Microsoft.VC*.CRT"), reverse=True))
    candidates.append(Path(os.environ.get("SystemRoot", r"C:\Windows")) / "System32")
    for candidate in candidates:
        if (candidate / "msvcp140.dll").is_file():
            return candidate
    return None


def windows_bundle(build_bin: Path, output_dir: Path) -> None:
    """Copy the DLLs of the build and the Visual C++ runtime next to the executable."""
    sources = sorted(build_bin.glob("*.dll"))
    crt = windows_crt_dir()
    if crt is None:
        raise SystemExit("the Visual C++ runtime is not found: install the Visual Studio C++ "
                         "workload or the Microsoft Visual C++ Redistributable")
    sources += [crt / name for name in WINDOWS_CRT_DLLS if (crt / name).is_file()]
    for dll in sources:
        if dll.parent != output_dir:
            copy_file(dll, output_dir / dll.name)

    names = sorted({dll.name for dll in sources})
    for name in ("msvcp140.dll", "vcruntime140.dll"):
        if name not in names:
            raise SystemExit(f"{name} is missing: the package would not start")
    total = sum((output_dir / name).lstat().st_size for name in names)
    print(f"Bundled {len(names)} DLLs ({human_size(total)}), including the C runtime from {crt}.")


def create_dmg(app: Path, dmg_path: Path) -> None:
    """Create a compressed .dmg holding *app* and a link to /Applications."""
    with tempfile.TemporaryDirectory(prefix="polyfit-dmg-") as tmp:
        staging = Path(tmp)
        shutil.copytree(app, staging / app.name, symlinks=True)
        (staging / "Applications").symlink_to("/Applications")
        if dmg_path.exists():
            dmg_path.unlink()
        res = run(["hdiutil", "create", "-volname", app.stem, "-srcfolder", str(staging),
                   "-ov", "-format", "UDZO", str(dmg_path)], check=False)
    if res.returncode != 0:
        raise SystemExit(f"failed to create DMG {dmg_path}: {res.stderr.strip()}")
    print(f"Created DMG: {dmg_path} ({human_size(dmg_path.stat().st_size)})")


def find_executable(build_dir: Path, config: str) -> tuple[Path, list[Path]]:
    """Return the built executable and the folders that hold the libraries."""
    system = platform.system()
    if system == "Darwin":
        exe = build_dir / "bin" / f"{APP_NAME}.app" / "Contents" / "MacOS" / APP_NAME
    elif system == "Windows":
        exe = build_dir / "bin" / config / f"{APP_NAME}.exe"
    else:
        exe = build_dir / "bin" / APP_NAME
    if not exe.is_file():
        raise SystemExit(f"{APP_NAME} executable not found: {exe}")
    lib_dirs = [path for path in (build_dir / "lib" / config, build_dir / "lib") if path.is_dir()]
    return exe, lib_dirs


def stage(args: argparse.Namespace) -> Path:
    system = platform.system()
    exe_src, lib_dirs = find_executable(Path(args.build_dir).resolve(), args.config)

    output = Path(args.output).resolve()
    if system == "Darwin" and output.suffix != ".app":
        output = output.with_name(output.name + ".app")
    if output.exists():
        shutil.rmtree(output)

    if system == "Darwin":
        build_app = exe_src.parent.parent.parent        # Contents/MacOS/PolyFit -> <name>.app
        if not (build_app / "Contents" / "Info.plist").is_file():
            raise SystemExit(f"no .app bundle around {exe_src}: build the CMake bundle first")
        # Info.plist, the icon, the executable and the resources are already in the bundle.
        copy_tree(build_app, output)
        exe_dst = output / "Contents" / "MacOS" / exe_src.name
        lib_dir = output / "Contents" / "Frameworks"
        lib_dir.mkdir()
        # The app writes a log next to itself; a release must not carry the build log.
        for log in output.rglob("*.log"):
            log.unlink()
        macos_bundle(exe_dst, lib_dir, lib_dirs)
        if args.dmg:
            create_dmg(output, output.with_suffix(".dmg"))
    else:
        exe_dst = output / exe_src.name
        copy_file(exe_src, exe_dst)
        # The shaders and the icons are loaded from 'resources' next to the executable.
        resources_src = exe_src.parent / "resources"
        if not resources_src.is_dir():
            raise SystemExit(f"required resource directory missing: {resources_src}")
        copy_tree(resources_src, output / "resources")
        if system == "Windows":
            windows_bundle(exe_src.parent, output)
        elif system == "Linux":
            lib_dir = output / "lib"
            lib_dir.mkdir()
            linux_bundle(exe_dst, lib_dir, lib_dirs)
        else:
            raise SystemExit(f"unsupported platform: {system}")
        if args.dmg:
            print("note: --dmg only applies to macOS; the package is a folder here", file=sys.stderr)

    print(f"Packaged {APP_NAME} to: {output}")
    return output


def main() -> None:
    parser = argparse.ArgumentParser(
        description=f"Package {APP_NAME} with the files it needs to run.",
        epilog=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--build-dir", required=True, help="CMake build directory.")
    parser.add_argument("--output", required=True, help="Output folder (.app on macOS).")
    parser.add_argument("--config", default="Release",
                        help="Build configuration of a Visual Studio build (default: Release).")
    parser.add_argument("--dmg", action="store_true",
                        help="macOS: also create a .dmg that installs by dragging.")
    stage(parser.parse_args())


if __name__ == "__main__":
    main()
