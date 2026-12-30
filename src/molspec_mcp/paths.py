"""Cross-platform environment discovery for molspec-mcp."""
from __future__ import annotations

import os
import shutil
import tempfile
from pathlib import Path


def _candidate_pymol_paths() -> list[Path]:
    home = Path.home()
    return [
        home / "miniconda3" / "envs" / "molviz" / "Scripts" / "pymol.exe",
        home / "miniconda3" / "envs" / "molviz" / "bin" / "pymol",
        home / "anaconda3" / "envs" / "molviz" / "Scripts" / "pymol.exe",
        home / "anaconda3" / "envs" / "molviz" / "bin" / "pymol",
        Path(r"C:\Program Files\PyMOL\PyMOL.exe"),
        Path("/Applications/PyMOL.app/Contents/MacOS/PyMOL"),
    ]


def pymol_exe() -> str | None:
    env = os.environ.get("PYMOL_EXE")
    if env and Path(env).exists():
        return env
    for cand in _candidate_pymol_paths():
        if cand.exists():
            return str(cand)
    for name in ("pymol", "pymol.exe"):
        found = shutil.which(name)
        if found:
            return found
    return None


def workdir() -> Path:
    env = os.environ.get("MOLSPEC_MCP_WORKDIR")
    p = Path(env).expanduser() if env else Path.home() / "molspec-mcp-out"
    p.mkdir(parents=True, exist_ok=True)
    return p


def tmpdir() -> Path:
    return Path(tempfile.gettempdir())
