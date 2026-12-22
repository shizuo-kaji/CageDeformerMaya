#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cross-platform out-of-tree builder for Maya plugins (keeps Dropbox clean)."""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parent
TARGETS = ['cageDeformer', 'cageDeformerARAP']
CANDIDATE_VERSIONS = ["2027", "2026", "2025", "2024", "2023", "2022", "2020", "2019", "2018", "2017", "2016", "2015", "2014"]


def find_cmake():
    found = shutil.which("cmake")
    if found:
        return found
    if sys.platform == "win32":
        for base in [
            Path(r"C:\Program Files\Microsoft Visual Studio"),
            Path(r"C:\Program Files (x86)\Microsoft Visual Studio"),
        ]:
            if base.is_dir():
                for hit in sorted(base.rglob("cmake.exe"), reverse=True):
                    return str(hit)
    raise RuntimeError("cmake not found. Install CMake or Visual Studio C++ tools.")


def find_vcvars64():
    for base in [
        Path(r"C:\Program Files\Microsoft Visual Studio"),
        Path(r"C:\Program Files (x86)\Microsoft Visual Studio"),
    ]:
        if base.is_dir():
            for hit in sorted(base.rglob("vcvars64.bat"), reverse=True):
                return str(hit)
    return None


def detect_maya_version(explicit=None):
    if explicit:
        return str(explicit)
    for v in CANDIDATE_VERSIONS:
        if sys.platform == "win32" and Path(f"C:/Program Files/Autodesk/Maya{v}/include/maya/MFnPlugin.h").is_file():
            return v
        if sys.platform == "darwin" and (
            Path(f"/Applications/Autodesk/maya{v}/devkit/include/maya/MFnPlugin.h").is_file()
            or Path(f"/Applications/Autodesk/maya{v}/include/maya/MFnPlugin.h").is_file()
        ):
            return v
        if Path(f"/usr/autodesk/maya{v}/include/maya/MFnPlugin.h").is_file():
            return v
    raise RuntimeError("No Autodesk Maya SDK found. Pass --maya <version> or --maya-location <path>.")


def find_eigen_hint():
    candidates = [
        os.environ.get("EIGEN3_INCLUDE_DIR", ""),
        str(Path(os.environ.get("CONDA_PREFIX", "")) / "Library" / "include" / "eigen3") if os.environ.get("CONDA_PREFIX") else "",
        str(Path.home() / "miniconda3" / "Library" / "include" / "eigen3"),
        str(Path.home() / "anaconda3" / "Library" / "include" / "eigen3"),
        "/opt/homebrew/include/eigen3",
        "/usr/local/include/eigen3",
        "/usr/include/eigen3",
        "C:/usr/include/eigen",
    ]
    for c in candidates:
        if c and (Path(c) / "Eigen" / "Dense").is_file():
            return c
    return ""


def main():
    parser = argparse.ArgumentParser(description="Build Maya plugins into plug-ins/<version>/")
    parser.add_argument("--maya", default=None, help="Maya version (e.g. 2027, 2024, 2019)")
    parser.add_argument("--maya-location", default=None, help="Explicit path to Maya installation")
    parser.add_argument("--config", default="Release", choices=["Release", "Debug"])
    parser.add_argument("--generator", default=None, help="CMake generator override")
    parser.add_argument("--allow-locked", action="store_true", help="Exit 0 even if running Maya locks a destination binary (fresh binary stays staged)")
    args = parser.parse_args()

    cmake = find_cmake()
    if args.maya:
        maya_ver = args.maya
    elif args.maya_location:
        m_ver = re.search(r"20\d\d", args.maya_location)
        if not m_ver:
            raise SystemExit("Could not infer Maya version from --maya-location; pass --maya <YEAR> explicitly.")
        maya_ver = m_ver.group(0)
    else:
        maya_ver = detect_maya_version(None)
    build_dir = Path(tempfile.gettempdir()) / "maya_plugin_builds" / f"{REPO_DIR.name}_{maya_ver}"
    stage_out = build_dir / "stage_plugins" / maya_ver
    dest_dir = REPO_DIR / "plug-ins" / maya_ver
    dest_dir.mkdir(parents=True, exist_ok=True)

    cfg_cmd = [
        cmake,
        "-S", str(REPO_DIR),
        "-B", str(build_dir),
        f"-DMAYA_VERSION={maya_ver}",
        f"-DMAYA_OUTPUT_DIR={stage_out}",
    ]
    if args.maya_location:
        cfg_cmd.append(f"-DMAYA_LOCATION={args.maya_location}")
    eigen_hint = find_eigen_hint()
    if eigen_hint:
        cfg_cmd.append(f"-DEIGEN3_INCLUDE_DIR={eigen_hint}")
    if sys.platform == "darwin" and not os.environ.get("CMAKE_OSX_DEPLOYMENT_TARGET") and maya_ver.isdigit():
        _yr_int = int(maya_ver)
        _dt = "10.13" if _yr_int <= 2022 else ("10.15" if _yr_int == 2023 else "11.0")
        cfg_cmd.append(f"-DCMAKE_OSX_DEPLOYMENT_TARGET={_dt}")
    if args.generator:
        cfg_cmd += ["-G", args.generator]
    elif sys.platform == "win32":
        vcvars = find_vcvars64()
        if vcvars and "\\18\\" in vcvars:
            cfg_cmd += ["-G", "Visual Studio 18 2026", "-A", "x64"]
        elif vcvars and "\\2022\\" in vcvars:
            cfg_cmd += ["-G", "Visual Studio 17 2022", "-A", "x64"]
        elif vcvars and "\\2019\\" in vcvars:
            cfg_cmd += ["-G", "Visual Studio 16 2019", "-A", "x64"]

    bld_cmd = [cmake, "--build", str(build_dir), "--config", args.config]

    if sys.platform == "win32" and not shutil.which("cl"):
        vcvars = find_vcvars64()
        if vcvars:
            def q(s):
                return f'"{s}"'
            full = f'{q(vcvars)} >nul && ' + " ".join(q(c) for c in cfg_cmd) + " && " + " ".join(q(c) for c in bld_cmd)
            print("Running:", full)
            subprocess.check_call(full, shell=True)
        else:
            subprocess.check_call(cfg_cmd)
            subprocess.check_call(bld_cmd)
    else:
        subprocess.check_call(cfg_cmd)
        subprocess.check_call(bld_cmd)

    ext = ".mll" if sys.platform == "win32" else (".bundle" if sys.platform == "darwin" else ".so")
    copied = []
    locked = []
    for t in TARGETS:
        src = stage_out / f"{t}{ext}"
        if src.is_file():
            dst = dest_dir / src.name
            try:
                shutil.copy2(src, dst)
                copied.append(dst)
                print("Installed:", dst)
            except PermissionError:
                locked.append((dst, src))
                print(f"[WARN] Destination locked by running Maya: {dst} (fresh build staged at {src})")
    if len(copied) + len(locked) != len(TARGETS):
        raise RuntimeError(f"Expected {len(TARGETS)} binaries, found {len(copied) + len(locked)}.")
    if locked and not args.allow_locked:
        print("Close Maya and re-run build.py (or pass --allow-locked) to overwrite locked binaries.", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
