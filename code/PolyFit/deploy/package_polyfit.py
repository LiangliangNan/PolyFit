#!/usr/bin/env python3
"""
Package a built PolyFit application with the files it needs to run.

Layouts:
  Linux/Windows (portable directory):
    <output>/
      PolyFit(.exe)
      lib/                 (Linux: runtime libraries, if any; e.g. Gurobi)
      *.dll                (Windows: the DLLs of the build and the C runtime)
      resources/           (shaders/ and icons/; the app loads them from here)

  macOS (.app bundle, plus a .dmg when --dmg is given):
    <output>.app/Contents/
      Info.plist, Resources/PolyFit.icns, Resources/shaders/, Resources/icons/
      MacOS/PolyFit, Frameworks/          (dependencies of the executable)

PolyFit links all its libraries statically. Gurobi, when the build found it, stays a
dynamic library. On Linux and macOS the script follows otool/ldd from the executable
and copies the libraries that are not part of the system. On Windows it copies the
DLLs of the build and the Visual C++ runtime, so the package starts on a machine
without the redistributable.

On macOS the app bundle is signed ad hoc by default. With --sign-identity and
--notarize-profile the bundle is signed with a Developer ID and the disk image is
notarized, which macOS needs for a downloaded disk image to open.

Usage examples (run from the repository root; the platform is detected from the
host, so each command works on the platform it names):

  # macOS: PolyFit.app plus a drag-to-install .dmg
  python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-macos --dmg

  # macOS: Developer ID signed and notarized .dmg
  python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-macos \
      --sign-identity "Developer ID Application: Name (TEAMID)" --dmg \
      --notarize-profile polyfit-notary

  # Linux: portable directory with lib/ and resources/
  python3 code/PolyFit/deploy/package_polyfit.py --build-dir build --output dist/PolyFit-linux

  # Windows: --config selects the folder of the Visual Studio build
  python code/PolyFit/deploy/package_polyfit.py --build-dir build --config Release --output dist/PolyFit-windows
"""
from __future__ import annotations

import argparse
import os
import platform
import plistlib
import shutil
import struct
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


def sign_binary(path: Path, identity: str, *, runtime: bool = False) -> None:
    """Sign one Mach-O file or an app bundle in place.

    The identity '-' makes an ad-hoc signature. A real identity gets a secure timestamp,
    and an app bundle also gets the hardened runtime that notarization requires.
    """
    cmd = ["codesign", "--force", "--sign", identity]
    if identity != "-":
        cmd.append("--timestamp")
        if runtime:
            cmd.append("--options")
            cmd.append("runtime")
    cmd.append(str(path))
    res = run(cmd, check=False)
    if res.returncode != 0:
        raise SystemExit(f"failed to sign {path}: {res.stderr.strip()}")


def sign_app(app: Path, identity: str) -> None:
    """Sign the completed app bundle in place and check its seal."""
    sign_binary(app, identity, runtime=True)
    res = run(["codesign", "--verify", "--deep", "--strict", "--verbose=2", str(app)], check=False)
    if res.returncode != 0:
        raise SystemExit(f"signature check of {app.name} failed: {res.stderr.strip() or res.stdout.strip()}")


def notarize_dmg(dmg_path: Path, profile: str, keychain: str | None) -> None:
    """Submit the disk image to Apple and staple the notarization ticket to it."""
    cmd = ["xcrun", "notarytool", "submit", str(dmg_path),
           "--keychain-profile", profile, "--wait"]
    if keychain:
        cmd.extend(["--keychain", keychain])
    res = run(cmd, check=False)
    if res.stdout:
        print(res.stdout, end="" if res.stdout.endswith("\n") else "\n")
    if res.stderr:
        print(res.stderr, file=sys.stderr, end="" if res.stderr.endswith("\n") else "\n")
    if res.returncode != 0:
        raise SystemExit(f"notarization failed for {dmg_path}: {res.stderr.strip()}")
    for command in (["xcrun", "stapler", "staple", str(dmg_path)],
                    ["xcrun", "stapler", "validate", str(dmg_path)]):
        res = run(command, check=False)
        if res.returncode != 0:
            raise SystemExit(f"{command[1]} failed for {dmg_path}: {res.stderr.strip() or res.stdout.strip()}")


def macos_bundle(exe: Path, lib_dir: Path, search_dirs: list[Path], sign_identity: str) -> None:
    """Copy and sign the dylibs that *exe* loads and that are not part of macOS."""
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
        sign_binary(lib, sign_identity, runtime=True)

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


def _finder_store(records: list[tuple[str, bytes, str, bytes]]) -> bytes:
    """Encode Finder properties as a .DS_Store file.

    The file is a buddy-allocated B-tree (Bud1). One leaf page holds the few
    records of the disk image window. Finder reads it when the image opens,
    so the layout needs no AppleScript and no Finder in a headless CI runner.
    """
    encoded = []
    for name, code, kind, value in sorted(records, key=lambda r: (r[0].lower(), r[1])):
        name_utf16 = name.encode("utf-16-be")
        item = (struct.pack(">I", len(name_utf16) // 2) + name_utf16
                + code + kind.encode("ascii"))
        if kind == "blob":
            item += struct.pack(">I", len(value))
        encoded.append(item + value)
    node = struct.pack(">II", 0, len(encoded)) + b"".join(encoded)
    if len(node) > 0x1000:
        raise SystemExit("the Finder layout needs more than one .DS_Store page")

    mem = bytearray(0x4000)
    mem[0:4] = b"Bud1"
    struct.pack_into(">III", mem, 4, 0x800, 0x800, 0x800)
    mem[16:32] = bytes([0, 0, 0x10, 0x0C, 0, 0, 0, 0x87,
                        0, 0, 0x20, 0x0B, 0, 0, 0, 0])
    # B-tree header at 0x20: root node, levels, records, nodes, page size.
    struct.pack_into(">IIIII", mem, 0x20, 2, 0, len(encoded), 1, 0x1000)
    # Allocator root block at 0x800: blocks and free lists by size.
    struct.pack_into(">I", mem, 0x800, 3)
    for index, address in enumerate((0x800 | 11, 0x20 | 5, 0x2000 | 13)):
        struct.pack_into(">I", mem, 0x808 + 4 * index, address)
    position = 0x808 + 256 * 4
    struct.pack_into(">I", mem, position, 1)
    mem[position + 4] = 4
    mem[position + 5:position + 9] = b"DSDB"
    struct.pack_into(">I", mem, position + 9, 1)
    position += 13
    for width in range(32):
        if width < 6 or width in (11, 13, 31):
            position += 4
            continue
        struct.pack_into(">II", mem, position, 1, 1 << width)
        position += 8
    mem[0x2000:0x2000 + len(node)] = node
    return b"\x00\x00\x00\x01" + bytes(mem)


def write_finder_layout(staging: Path, app_name: str) -> None:
    """Place *app_name* on the left and Applications on the right of the window."""
    def icon_location(x: int, y: int) -> bytes:
        return struct.pack(">IIII", x, y, 0xFFFFFFFF, 0xFFFF0000)

    window = {
        "ContainerShowSidebar": False,
        "PreviewPaneVisibility": False,
        "ShowPathbar": False,
        "ShowSidebar": False,
        "ShowStatusBar": False,
        "ShowTabView": False,
        "ShowToolbar": False,
        "SidebarWidth": 0,
        "WindowBounds": "{{200, 380}, {660, 400}}",
    }
    view = {
        "viewOptionsVersion": 1,
        "backgroundType": 0,
        "backgroundColorRed": 1.0,
        "backgroundColorGreen": 1.0,
        "backgroundColorBlue": 1.0,
        "gridOffsetX": 0.0,
        "gridOffsetY": 0.0,
        "gridSpacing": 100.0,
        "arrangeBy": "none",
        "showIconPreview": True,
        "showItemInfo": False,
        "labelOnBottom": True,
        "textSize": 16.0,
        "iconSize": 128.0,
        "scrollPositionX": 0.0,
        "scrollPositionY": 0.0,
    }
    records = [
        (".", b"vSrn", "long", struct.pack(">I", 1)),
        (".", b"icvl", "type", b"icnv"),
        (".", b"bwsp", "blob", plistlib.dumps(window, fmt=plistlib.FMT_BINARY)),
        (".", b"icvp", "blob", plistlib.dumps(view, fmt=plistlib.FMT_BINARY)),
        (app_name, b"Iloc", "blob", icon_location(180, 190)),
        ("Applications", b"Iloc", "blob", icon_location(480, 185)),
    ]
    (staging / ".DS_Store").write_bytes(_finder_store(records))


def create_dmg(app: Path, dmg_path: Path, sign_identity: str = "-",
               notarize_profile: str | None = None,
               notarize_keychain: str | None = None) -> None:
    """Create a compressed .dmg with the app and a drag-to-Applications window."""
    with tempfile.TemporaryDirectory(prefix="polyfit-dmg-") as tmp:
        staging = Path(tmp)
        shutil.copytree(app, staging / app.name, symlinks=True)
        (staging / "Applications").symlink_to("/Applications")
        write_finder_layout(staging, app.name)
        if dmg_path.exists():
            dmg_path.unlink()
        res = run(["hdiutil", "create", "-volname", app.stem, "-srcfolder", str(staging),
                   "-ov", "-format", "UDZO", str(dmg_path)], check=False)
    if res.returncode != 0:
        raise SystemExit(f"failed to create DMG {dmg_path}: {res.stderr.strip()}")
    print(f"Created DMG: {dmg_path} ({human_size(dmg_path.stat().st_size)})")
    if sign_identity != "-":
        sign_binary(dmg_path, sign_identity)
        res = run(["codesign", "--verify", "--verbose=2", str(dmg_path)], check=False)
        if res.returncode != 0:
            raise SystemExit(f"signature check of {dmg_path.name} failed: {res.stderr.strip() or res.stdout.strip()}")
    if notarize_profile:
        notarize_dmg(dmg_path, notarize_profile, notarize_keychain)
        print(f"Notarized DMG: {dmg_path}")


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
        # Older builds copied the resources into Contents/MacOS, where codesign treats
        # them as nested code. Move them beside the icon in Contents/Resources.
        legacy_resources = exe_dst.parent / "resources"
        if legacy_resources.is_dir():
            macos_resources = output / "Contents" / "Resources"
            for item in legacy_resources.iterdir():
                destination = macos_resources / item.name
                if destination.exists():
                    if destination.is_dir():
                        shutil.rmtree(destination)
                    else:
                        destination.unlink()
                shutil.move(str(item), str(destination))
            legacy_resources.rmdir()
        if args.notarize_profile and args.sign_identity == "-":
            raise SystemExit("--notarize-profile needs a real --sign-identity (not ad hoc)")
        macos_bundle(exe_dst, lib_dir, lib_dirs, args.sign_identity)
        sign_app(output, args.sign_identity)
        if args.dmg:
            if args.sign_identity == "-":
                print("warning: an ad-hoc signed DMG is rejected by Gatekeeper when it is "
                      "downloaded on macOS 26. Use a Developer ID identity and notarization.",
                      file=sys.stderr)
            create_dmg(output, output.with_suffix(".dmg"), args.sign_identity,
                       args.notarize_profile, args.notarize_keychain)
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
    parser.add_argument("--sign-identity",
                        default=os.environ.get("MACOS_SIGN_IDENTITY", "-"),
                        help="macOS: code signing identity (default: ad hoc, '-')")
    parser.add_argument("--notarize-profile",
                        default=os.environ.get("MACOS_NOTARY_PROFILE"),
                        help="macOS: notarytool keychain profile for notarization")
    parser.add_argument("--notarize-keychain",
                        default=os.environ.get("MACOS_NOTARY_KEYCHAIN"),
                        help="macOS: keychain file that holds the notary profile")
    stage(parser.parse_args())


if __name__ == "__main__":
    main()
