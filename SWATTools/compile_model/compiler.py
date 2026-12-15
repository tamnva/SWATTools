"""Python API for compiling the bundled SWAT source.

The original SWAT model code was obtained from the SWAT team's
``swat2012`` repository at commit
https://github.com/swat-model/swat2012/commit/ee2edded7473aad85690ab61ff56f4a15ac29051.
"""

from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess
from typing import Sequence

from .executable import packaged_executable

PACKAGE_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SOURCE = PACKAGE_ROOT / "model_code"
DEFAULT_OUTPUT = packaged_executable()
BUILD_SCRIPT = PACKAGE_ROOT / "data" / "compile_swat.ps1"
DEFAULT_FLAGS = ("-O2", "-ffree-line-length-none", "-fallow-argument-mismatch", "-static")


def _ordered_sources(source: Path) -> list[Path]:
    """Order Fortran files so module providers precede their users."""
    files = sorted(source.glob("*.f90"))
    if not files:
        raise FileNotFoundError(f"No Fortran source files found in {source}")
    modules: dict[str, Path] = {}
    dependencies: dict[Path, set[str]] = {}
    for file in files:
        content = file.read_text(encoding="utf-8", errors="replace")
        for match in re.finditer(r"(?im)^\s*module\s+(?!procedure\b|subroutine\b|function\b)(\w+)", content):
            name = match.group(1).lower()
            if name in modules:
                raise ValueError(f"Duplicate Fortran module: {name}")
            modules[name] = file
        dependencies[file] = {
            match.group(1).lower()
            for match in re.finditer(r"(?im)^\s*use\s*(?:::)?\s*(\w+)", content)
        }
    remaining = set(files)
    ordered: list[Path] = []
    while remaining:
        ready = sorted(
            file for file in remaining
            if not any(modules.get(name) in remaining for name in dependencies[file])
        )
        if not ready:
            raise ValueError(f"Unresolved cyclic module dependencies: {sorted(map(str, remaining))}")
        ordered.extend(ready)
        remaining.difference_update(ready)
    return ordered


def compile_swat(
    *,
    compiler: str | Path | None = None,
    source: str | Path = DEFAULT_SOURCE,
    output: str | Path = DEFAULT_OUTPUT,
    compiler_flags: Sequence[str] | None = None,
    powershell: str = "powershell",
) -> Path:
    """Compile SWAT Fortran sources and return the resulting executable path.

    Windows keeps using the repository PowerShell build script. Linux and other
    POSIX systems invoke ``gfortran`` directly with the same module ordering
    and compiler flags.
    """
    source_path, output_path = Path(source).resolve(), Path(output).resolve()
    if not source_path.is_dir():
        raise FileNotFoundError(f"SWAT source directory not found: {source_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    flags = list(DEFAULT_FLAGS if compiler_flags is None else compiler_flags)
    if os.name == "nt":
        command = [powershell, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                   str(BUILD_SCRIPT), "-Source", str(source_path), "-Output", str(output_path)]
        if compiler is not None:
            command.extend(["-Compiler", str(Path(compiler).resolve())])
        if compiler_flags is not None:
            command.extend(["-CompilerFlags", *compiler_flags])
    else:
        compiler_path = str(compiler) if compiler is not None else shutil.which("gfortran")
        if not compiler_path:
            raise FileNotFoundError("gfortran was not found on PATH; install a Linux Fortran compiler")
        build = source_path / ".swat_build"
        build.mkdir(exist_ok=True)
        command = [compiler_path, *flags, *map(str, _ordered_sources(source_path)), "-o", str(output_path)]
        try:
            subprocess.run(command, cwd=build, check=True)
        finally:
            shutil.rmtree(build, ignore_errors=True)
    return output_path
