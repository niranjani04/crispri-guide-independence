"""File checksums. RECONSTRUCTED; see README_RECONSTRUCTION.md."""
import hashlib
from pathlib import Path


def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(Path(path), "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def git_info():
    """Commit and dirty flag for the repository containing this file.

    RECONSTRUCTED: required by scripts/13_run_guide_transfer.py, which additionally runs
    `git show <commit>:./<path>` and asserts the working tree matches the commit. That check
    cannot pass unless the project tree is a git repository with these sources committed.
    """
    import subprocess
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    def git(*a):
        return subprocess.check_output(["git", *a], cwd=root, text=True).strip()
    try:
        return {"commit": git("rev-parse", "HEAD"),
                "dirty": bool(git("status", "--porcelain")),
                "branch": git("rev-parse", "--abbrev-ref", "HEAD")}
    except Exception as exc:
        return {"commit": None, "dirty": None, "branch": None, "error": str(exc)}
