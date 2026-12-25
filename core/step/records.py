"""Shared file formats. Private objects are never written into the public tables."""
from fractions import Fraction as Q
from pathlib import Path
import csv
import gzip
import hashlib
import json

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

METHODS = ("F", "B", "M", "FB", "Q", "S-only", "SW")
TOL = Q(1, 10**7)


def serial(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), default=str, allow_nan=False)


def fingerprint(x):
    return hashlib.sha256(serial(x).encode("ascii")).hexdigest()


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as fp:
        for buf in iter(lambda: fp.read(1024 * 1024), b""):
            digest.update(buf)
    return digest.hexdigest()


def dump(path, value):
    with path.open("x", encoding="ascii", newline="\n") as fp:
        json.dump(value, fp, sort_keys=True, indent=2, default=str, allow_nan=False)
        fp.write("\n")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


def write(path, rows, fields=None):
    names = fields if fields is not None else list(rows[0])
    with path.open("x", encoding="utf-8", newline="") as fp:
        out = csv.DictWriter(fp, fieldnames=names, lineterminator="\n")
        out.writeheader()
        for row in rows:
            assert set(row) == set(names)
            out.writerow(row)


def seal(folder, label="FILES.sha256"):
    names = sorted(p.name for p in folder.iterdir() if p.is_file())
    assert label not in names and names
    with (folder / label).open("x", encoding="ascii", newline="\n") as fp:
        for name in names:
            fp.write(sha(folder / name) + "  " + name + "\n")


def verify(folder, label="FILES.sha256"):
    seen = set()
    for line in (folder / label).read_text(encoding="ascii").splitlines():
        code, name = line.split("  ", 1)
        assert name == Path(name).name and name not in seen and not (folder / name).is_symlink()
        assert sha(folder / name) == code
        seen.add(name)
    assert seen == {p.name for p in folder.iterdir() if p.is_file()} - {label}


def private_write(path, record):
    data = serial(record).encode("ascii")
    with path.open("xb") as out:
        with gzip.GzipFile(filename="", mode="wb", fileobj=out, compresslevel=4, mtime=0) as fp:
            fp.write(data)
    return sha(path)


def private_read(path):
    with gzip.open(path, "rt", encoding="ascii") as fp:
        return json.load(fp)
