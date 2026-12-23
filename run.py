"""One-step launcher: checks environment and files, then runs the program."""

from __future__ import annotations

import importlib.metadata
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
REQUIRED_FILES = [
    ROOT / "data" / "pipes_double_pipe.json",
    ROOT / "data" / "shell_tube_tables.json",
    ROOT / "data" / "plate_tables.json",
    SRC / "common.py",
    SRC / "properties.py",
    SRC / "double_pipe.py",
    SRC / "shell_tube.py",
    SRC / "plate.py",
    SRC / "advisor.py",
    SRC / "main.py",
]


def check_python() -> bool:
    if sys.version_info < (3, 11):
        print(f"[FAIL] Python 3.11+ required, found {sys.version.split()[0]}")
        return False
    print(f"[OK] Python {sys.version.split()[0]}")
    return True


def check_files() -> bool:
    missing = [str(p.relative_to(ROOT)) for p in REQUIRED_FILES if not p.is_file()]
    if missing:
        print(f"[FAIL] Missing files: {', '.join(missing)}")
        return False
    print("[OK] Required files present")
    return True


def check_requirements() -> bool:
    req_file = ROOT / "requirements.txt"
    if not req_file.is_file():
        print("[FAIL] Missing requirements.txt")
        return False
    missing = []
    for line in req_file.read_text(encoding="utf-8").splitlines():
        pkg = line.split("#", 1)[0].strip()
        if not pkg:
            continue
        name = pkg.split("==")[0].split(">=")[0].split("<=")[0].strip()
        try:
            importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            missing.append(name)
    if missing:
        print(f"[FAIL] Missing packages: {', '.join(missing)} (run: pip install -r requirements.txt)")
        return False
    print("[OK] Requirements satisfied")
    return True


def main() -> int:
    if not (check_python() and check_files() and check_requirements()):
        return 1
    sys.path.insert(0, str(SRC))
    print()
    import main as app

    app.main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
