"""Commit a reviewed set of local management edits without replacing TxtInOut."""
from __future__ import annotations

import os
from pathlib import Path
import shutil
import tempfile

from .management import Assignment
from .management_project import InputEdit, plan_edits
from .reservoir_scenario import Project, read_project


def _unchanged(edit: InputEdit) -> bool:
    if edit.path.is_symlink():
        return False
    if edit.before is None:
        return not edit.path.exists()
    return edit.path.is_file() and edit.path.read_bytes() == edit.before


def update_management(project: Project, plans: tuple[Assignment, ...], preview: list[InputEdit]) -> Path:
    """Back up just the affected inputs and roll back replacements on write failure."""
    if not preview:
        raise ValueError("There are no changed management inputs.")
    current = read_project(project.folder)
    if current != project or plan_edits(current, plans) != preview:
        raise ValueError("Inputs changed after preview. Reload the project and review the edits again.")

    folder = project.folder
    with tempfile.TemporaryDirectory(dir=folder, prefix=".management-") as directory:
        stage = Path(directory)
        for edit in preview:
            pending = stage / edit.path.name
            pending.write_bytes(edit.after)
            if edit.before is not None:
                shutil.copymode(edit.path, pending)

        backup = Path(tempfile.mkdtemp(dir=folder.parent, prefix=f"{folder.name}_management_backup_"))
        for edit in preview:
            if edit.before is not None:
                saved = backup / edit.path.name
                saved.write_bytes(edit.before)
                shutil.copystat(edit.path, saved)
        new_names = [edit.path.name for edit in preview if edit.before is None]
        if new_names:
            (backup / "new-files.txt").write_text("\n".join(new_names) + "\n", encoding="utf-8")

        applied = []
        try:
            for edit in preview:
                if not _unchanged(edit):
                    raise ValueError(f"{edit.path.name} changed during update. Reload the project.")
                os.replace(stage / edit.path.name, edit.path)
                applied.append(edit)
        except (OSError, ValueError) as error:
            failed = []
            for edit in reversed(applied):
                try:
                    if edit.before is None:
                        edit.path.unlink()
                    else:
                        restored = stage / edit.path.name
                        shutil.copy2(backup / edit.path.name, restored)
                        os.replace(restored, edit.path)
                except OSError:
                    failed.append(edit.path.name)
            if failed:
                raise OSError(f"Restore {', '.join(failed)} from backup {backup}.") from error
            raise
    return backup
