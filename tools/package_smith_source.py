#!/usr/bin/env python3
"""Reproducible source-only capsule for the native Smith CLI."""
from pathlib import Path
import gzip
import hashlib
import io
import sys
import tarfile


def main():
    root = Path(__file__).resolve().parent.parent
    output = Path(sys.argv[1]).resolve()
    if output.exists():
        raise SystemExit("output already exists")
    inputs = ["LICENSE", "README.md", "syzygy.cabal", "cabal.project",
              "tools/verify_smith_cli.py", "tools/package_smith_source.py"]
    for directory in ("src", "app", "test", "bench"):
        inputs.extend(str(p.relative_to(root)) for p in (root / directory).rglob("*.hs"))
    entries = {}
    for name in sorted(set(inputs)):
        path = root / name
        if not path.is_file() or path.is_symlink():
            raise SystemExit("invalid source entry: " + name)
        entries[name] = path.read_bytes()
    entries["SOURCE-MANIFEST.sha256"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in entries.items()
    ).encode("ascii")
    with output.open("xb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.USTAR_FORMAT) as archive:
            for name, data in sorted(entries.items()):
                info = tarfile.TarInfo(name)
                info.size = len(data)
                info.mode = 0o644
                info.mtime = 0
                info.uid = 0
                info.gid = 0
                archive.addfile(info, io.BytesIO(data))
    print(f"SMITH-SOURCE {output.stat().st_size} bytes {hashlib.sha256(output.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 tools/package_smith_source.py OUTPUT.tar.gz")
    main()
