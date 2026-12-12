"""Rebuild and check the one-thirteenth proof in a disposable directory.

Run with Python 3.9 or newer, clang++ on PATH, no installed Python packages.
All original inputs and saved outputs remain unchanged.
"""

from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Assertions required")

root = Path(__file__).resolve().parent
replay = root / "thirteenth_replay"
flags = [
    "clang++",
    "-std=c++17",
    "-O3",
    "-Wall",
    "-Wextra",
    "-ftrapv",
    "-fsanitize=undefined",
    "-fsanitize-trap=undefined",
]
py = [sys.executable, "-I", "-B"]


def check_rows():
    raw = (replay / "replay_high.cpp").read_text()
    data = raw.split("static const Row rows[]={", 1)[1].split("};", 1)[0]
    actual = [
        list(map(int, re.findall(r"-?\d+", line)))
        for line in data.splitlines()
        if line.strip()
    ]
    expected = [
        list(map(int, line.split()))
        for line in (root / "high_rows.txt").read_text().splitlines()
    ]
    assert actual == expected and len(expected) == 63
    print("Equal high profiles", len(expected), flush=True)


def verify(folder):
    def build(source, shared=False):
        name = source.stem + (".so" if shared else "")
        extra = ["-shared", "-fPIC"] if shared else []
        subprocess.run(
            flags + extra + [str(source), "-o", name], cwd=folder, check=True
        )
        return [str(folder / name)]

    def run(expected, cmd, data=None):
        print("Checking", expected.name, flush=True)
        result = subprocess.run(
            cmd, cwd=folder, input=data, stdout=subprocess.PIPE, check=True
        )
        if result.stdout != expected.read_bytes():
            raise ValueError("Output differs for " + expected.name)

    for name in ("low_thirteenth.py", "tilt_certificate.py", "high_rows.txt"):
        shutil.copyfile(root / name, folder / name)
    for name in (
        "low_review.py",
        "low_review_join.py",
        "low_review_tilt.py",
        "replay_tail.py",
    ):
        shutil.copyfile(replay / name, folder / name)

    run(
        replay / "low_review_join.txt",
        py
        + ["low_review_join.py", "low_review.py", "high_rows.txt", "low_thirteenth.py"],
    )
    run(root / "tilt_certificate.txt", py + ["tilt_certificate.py"])
    run(replay / "low_review_tilt.txt", py + ["low_review_tilt.py", "high_rows.txt"])
    build(root / "low_mass.cpp", True)
    run(root / "low_thirteenth.txt", py + ["low_thirteenth.py"])
    build(replay / "low_review_mass.cpp", True)
    run(replay / "low_review.txt", py + ["low_review.py"])
    run(
        root / "thirteenth_high.txt",
        build(root / "thirteenth_high.cpp"),
        (folder / "high_rows.txt").read_bytes(),
    )
    run(replay / "replay_tail.txt", py + ["replay_tail.py"])
    run(replay / "replay_high.txt", build(replay / "replay_high.cpp"))


if __name__ == "__main__":
    check_rows()
    with tempfile.TemporaryDirectory() as work:
        verify(Path(work))
    print("All eight outputs matched byte for byte.")
