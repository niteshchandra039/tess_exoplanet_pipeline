"""
utils/provenance.py — Record what produced a result.

Written into every ``*_metadata.json`` under ``"provenance"``: the git commit of the
pipeline source (and whether the working tree had uncommitted changes), the Python and
key package versions, and the TOI table used (path, size, modification time, SHA-256).
"""

from __future__ import annotations

import datetime
import hashlib
import platform
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

PACKAGES = ("tess-pipeline", "numpy", "scipy", "pymc", "pytensor", "exoplanet", "exoplanet-core",
            "celerite2", "arviz", "lightkurve", "astropy", "astroquery", "transitleastsquares",
            "pandas", "batman-package", "numba", "isoclassify")


def _git(args: list[str], cwd: Path) -> str | None:
    try:
        out = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip() if out.returncode == 0 else None


def git_state(source: Path | None = None) -> dict[str, Any]:
    """Commit hash and dirty flag of the repository containing ``source`` (default: this package)."""
    here = (source or Path(__file__)).resolve().parent
    commit = _git(["rev-parse", "HEAD"], here)
    if commit is None:
        return {"commit": None, "dirty": None, "note": "not a git checkout"}
    status = _git(["status", "--porcelain", "--untracked-files=no"], here)
    return {"commit": commit, "dirty": bool(status), "branch": _git(["rev-parse", "--abbrev-ref", "HEAD"], here)}


def package_versions(packages: tuple[str, ...] = PACKAGES) -> dict[str, str | None]:
    out: dict[str, str | None] = {}
    for name in packages:
        try:
            out[name] = version(name)
        except PackageNotFoundError:
            out[name] = None
    return out


def file_fingerprint(path: Path | None) -> dict[str, Any] | None:
    """Path, size, modification time (UTC) and SHA-256 of a file; None if absent."""
    if path is None or not Path(path).is_file():
        return None
    path = Path(path)
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    st = path.stat()
    return {"path": str(path), "name": path.name, "bytes": st.st_size,
            "mtime_utc": datetime.datetime.fromtimestamp(st.st_mtime, datetime.timezone.utc).isoformat(),
            "sha256": h.hexdigest()}


def provenance() -> dict[str, Any]:
    """Full provenance record (cheap: one git call pair and one hash of the TOI table)."""
    from tess_pipeline.catalogs.nasa_archive import _find_local_archive_csv

    return {
        "git": git_state(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "host": platform.node(),
        "packages": package_versions(),
        "toi_table": file_fingerprint(_find_local_archive_csv()),
    }
