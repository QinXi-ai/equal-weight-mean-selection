"""Check current coverage plans, file lengths and SHA-256 digests against replay receipts.

Does not substitute for replay_table. Source files which changed since the end
of a replay are reported separately, since later extensions add new entries.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import proof_catalog as cat
import replay_table


def hash_file(path):
    with path.open("rb") as f:
        h = sha256()
        while data := f.read(1024*1024):
            h.update(data)
        return h.hexdigest()


def require(ok, *context):
    if not ok:
        raise ValueError(context)


def audit(path, previous):
    data = json.loads(path.read_text(encoding="utf-8"))
    keys = []
    groups = data["groups"]
    require(groups, path, "no plans")
    for name, recorded in groups.items():
        plan = tuple(replay_table.plan(name))
        if any(k.startswith("fill") for k in plan):
            plan = tuple(dict.fromkeys(("hypergeom","hyperedge") + plan))
        require(plan == tuple(recorded), path, name, "plan mismatch")
        keys.extend(plan)
    files = data["files"]
    require(set(files) == set(keys), path, "coverage mismatch")
    size = 0
    for k, row in files.items():
        cert = cat.file(k)
        require(row["file"] == cert.relative_to(cat.HERE).as_posix(), k, "filename")
        before = cert.stat()
        stamp = (before.st_size, before.st_mtime_ns)
        if k in previous:
            oldstamp, digest = previous[k]
            require(oldstamp == stamp, k, "changed during checks")
        else:
            digest = hash_file(cert)
            after = cert.stat()
            require(stamp == (after.st_size,after.st_mtime_ns), k, "changed during checks")
            previous[k] = (stamp,digest)
        require(row["bytes"] == before.st_size, k, "length")
        require(row["sha256"] == digest, k, "hash")
        size += before.st_size
    print("PASS plans and digests",path.name,list(groups),"files",len(files),"bytes",size,flush=True)
    modified = [name for name,digest in data.get("scripts_at_completion",{}).items()
                if not (cat.HERE/name).is_file() or hash_file(cat.HERE/name) != digest]
    if modified:
        print("Source changes since replay",modified,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts",type=Path,nargs="+")
    seen = {}
    for receipt in parser.parse_args().receipts:
        audit(receipt,seen)
    print("PASS unique certificates",len(seen))
