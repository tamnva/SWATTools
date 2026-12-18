"""Platform-aware names and locations for classic SWAT executables."""

from __future__ import annotations

import os
import sys
from pathlib import Path


PACKAGE_DATA = Path(__file__).resolve().parent.parent / "data" / "default_data"


def packaged_executable_name(platform: str | None = None) -> str:
    """Return the packaged executable filename for the current platform."""
    return "swat_window.exe" if (platform or sys.platform) == "win32" else "swat_linux"


def packaged_executable(data_dir: str | Path = PACKAGE_DATA) -> Path:
    """Return the platform-specific packaged SWAT executable path."""
    return Path(data_dir) / packaged_executable_name()


def model_executable(model_dir: str | Path) -> Path:
    """Find the preferred executable in a prepared TxtInOut directory.

    The platform-native name is preferred, with historical names retained as
    compatibility fallbacks for existing model folders.
    """
    model_dir = Path(model_dir)
    names = (
        ("swat_window.exe", "swat.exe", "swat_linux", "swat")
        if os.name == "nt"
        else ("swat_linux", "swat", "swat_window.exe", "swat.exe")
    )
    for name in names:
        candidate = model_dir / name
        if candidate.is_file():
            return candidate
    return model_dir / names[0]


def make_executable(path: str | Path) -> Path:
    """Ensure a copied Linux executable has a user execute bit."""
    path = Path(path)
    if os.name != "nt" and path.is_file():
        path.chmod(path.stat().st_mode | 0o111)
    return path


__all__ = ["make_executable", "model_executable", "packaged_executable", "packaged_executable_name"]
