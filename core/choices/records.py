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


def load_references(analysis, widths):
    chosen = read(analysis / "selection.csv")
    rates = [v for v in read(analysis / "components.csv") if Q(v["delta"]) == 0]
    ranges = read(widths / "components.csv")
    with (analysis / "bounds.jsonl").open(encoding="utf-8") as fp:
        bounds = [v for v in map(json.loads, fp) if Q(v["delta"]) == 0]
    assert len(chosen) == len({v["key"] for v in chosen}) == 700
    assert len(rates) == len(ranges) == len(bounds) == 701
    out = {}
    for r, u, b in zip(rates, ranges, bounds, strict=True):
        key = (r["key"], int(r["component"]))
        assert key not in out and r["exact_all"] == "1"
        assert key == (u["key"], int(u["component"])) == (b["key"], int(b["component"]))
        assert all(Q(r[k]) == Q(u[k]) for k in ("start", "end"))
        assert Q(r["M"]) == Q(u["S"]) == Q(b["M"])
        assert chosen[int(r["seq"])]["key"] == key[0]
        assert Q(r["peak_R"]) >= 0 and Q(u["W"]) >= 0
        out[key] = dict(rate=r, width=u, axes=b["axes_hash"])
    return chosen, out
