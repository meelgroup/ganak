import csv
import hashlib
import lzma
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

# Zenodo's versioned competition records, Track 1 only.
ARCHIVES = {
    "2023": ("10012864", "169732f0ff11bd85f30a89a49a5d9dd567b6817b8850d3ec20db8abd70700851"),
    "2024": ("14249068", "63361fc3ac1b0fe512bc44e56524a65fc3ca81472a202046b8e50d15e76c7367"),
}


def checksum(path, output=None):
    digest = hashlib.sha256()
    opener = lzma.open if path.suffix == ".xz" else open
    with opener(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
            if output is not None:
                output.write(chunk)
    return digest.hexdigest()


def stage(rows, dest):
    dest.mkdir()
    for row in rows:
        src = Path(row["source"])
        with (dest / row["name"]).open("wb") as out:
            if checksum(src, out) != row["sha256"]:
                raise ValueError(f"Input checksum mismatch: {src}")


def existing(row, roots):
    for root in roots:
        for suffix in (".xz", ""):
            path = root / (row["name"] + suffix)
            if path.is_file():
                try:
                    if checksum(path) == row["sha256"]:
                        return path
                except (lzma.LZMAError, EOFError):
                    pass
                print(f"Invalid input checksum or compression: {path}", file=sys.stderr)
    return None


def restore(year, missing, dest):
    record, expected = ARCHIVES[year]
    filename = f"mc{year}-track1-mc_competition.tar"
    url = f"https://zenodo.org/records/{record}/files/{filename}?download=1"
    print(f"Downloading MC{year} Track 1 for {len(missing)} inputs from {url}", flush=True)
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        tmp = Path(tmp)
        archive = tmp / filename
        subprocess.run(
            [
                "curl",
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--retry",
                "3",
                "--connect-timeout",
                "30",
                "--speed-limit",
                "1024",
                "--speed-time",
                "90",
                "--output",
                str(archive),
                url,
            ],
            check=True,
        )
        if checksum(archive) != expected:
            raise ValueError(f"Archive checksum mismatch: {url}")
        with tarfile.open(archive, "r:") as tar:
            for member in tar:
                basename = Path(member.name).name
                if not member.isfile() or not basename.endswith(".cnf.xz"):
                    continue
                row = missing.get(basename[:-3])
                if row is None:
                    continue
                path = tmp / basename
                with tar.extractfile(member) as stream, path.open("wb") as out:
                    shutil.copyfileobj(stream, out)
                if checksum(path) != row["sha256"]:
                    raise ValueError(f"Input checksum mismatch: {member.name}")
                final = dest / basename
                path.replace(final)
                row["source"] = str(final.resolve())
                del missing[row["name"]]
        if missing:
            raise ValueError(f"{filename} is missing: {', '.join(sorted(missing))}")


def select(dest, extra_roots):
    with open("manifest.csv") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 400 or len({r["name"] for r in rows}) != 400:
        raise ValueError("Expected 400 distinct inputs")
    roots = list(dict.fromkeys([dest, *extra_roots]))
    missing = {year: {} for year in ARCHIVES}
    for row in rows:
        name = row["name"]
        src = existing(row, roots)
        row.update(source=str(src.resolve()) if src else "")
        if src is None:
            missing[name[2:6]][name] = row
    for year, needed in missing.items():
        if needed:
            restore(year, needed, dest)
    with open("selected.tmp", "w") as stream:
        writer = csv.DictWriter(stream, rows[0])
        writer.writeheader()
        writer.writerows(rows)
    Path("selected.tmp").replace("selected.csv")
    print(f"Verified all {len(rows)} benchmark inputs.", flush=True)


if __name__ == "__main__":
    select(Path(sys.argv[1]), [Path(arg) for arg in sys.argv[2:]])
