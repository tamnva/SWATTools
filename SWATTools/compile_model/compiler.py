"""Python API for compiling the bundled SWAT source on Windows."""

from pathlib import Path
import subprocess
from typing import Sequence


PACKAGE_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SOURCE = PACKAGE_ROOT / "model_code"
DEFAULT_OUTPUT = PACKAGE_ROOT / "data" / "swat_compiled.exe"
BUILD_SCRIPT = PACKAGE_ROOT / "data" / "compile_swat.ps1"


def compile_swat(
    *,
    compiler: str | Path | None = None,
    source: str | Path = DEFAULT_SOURCE,
    output: str | Path = DEFAULT_OUTPUT,
    compiler_flags: Sequence[str] | None = None,
    powershell: str = "powershell",
) -> Path:
    """Compile SWAT Fortran sources and return the resulting executable path.

    The PowerShell build script performs module dependency ordering. ``source``
    and ``output`` may be overridden for development or CI builds.
    """
    source_path, output_path = Path(source).resolve(), Path(output).resolve()
    if not source_path.is_dir():
        raise FileNotFoundError(f"SWAT source directory not found: {source_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    command = [powershell, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
               str(BUILD_SCRIPT), "-Source", str(source_path), "-Output", str(output_path)]
    if compiler is not None:
        command.extend(["-Compiler", str(Path(compiler).resolve())])
    if compiler_flags is not None:
        command.extend(["-CompilerFlags", *compiler_flags])
    subprocess.run(command, check=True)
    return output_path
