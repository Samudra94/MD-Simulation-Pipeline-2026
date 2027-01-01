#!/usr/bin/env python3
"""
generate_sha256_manifest.py — POSIX LF Flat SHA-256 Archive Manifest Generator & Verifier (v2.0.0)

Writes flat, relative POSIX-formatted SHA256SUMS.txt (compatible with 'sha256sum -c SHA256SUMS.txt')
without circular self-hash rows or -1 byte placeholders.
"""
from __future__ import annotations

import argparse
import hashlib
import os
from typing import Optional


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def generate(directory: str, out_name: str = "SHA256SUMS.txt") -> str:
    entries = sorted(
        fn for fn in os.listdir(directory)
        if fn != out_name and os.path.isfile(os.path.join(directory, fn))
    )
    out_path = os.path.join(directory, out_name)
    lines = [f"{sha256_file(os.path.join(directory, fn))}  {fn}" for fn in entries]
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"[OK] Wrote {len(lines)} POSIX LF SHA-256 entries -> {out_path}")
    return out_path


def verify(directory: str, sum_name: str = "SHA256SUMS.txt") -> bool:
    sum_path = os.path.join(directory, sum_name)
    with open(sum_path, "rb") as fh:
        raw = fh.read()
    if b"\r\n" in raw:
        raise AssertionError(f"{sum_path} contains CRLF line endings; expected POSIX LF.")
    ok = 0
    bad = 0
    for line in raw.decode("utf-8").splitlines():
        if not line.strip():
            continue
        exp_h, fn = line.split("  ", 1)
        fp = os.path.join(directory, fn)
        if os.path.exists(fp) and sha256_file(fp) == exp_h:
            ok += 1
        else:
            print(f"[FAIL] {fn}")
            bad += 1
    print(f"[{'PASS' if bad == 0 else 'FAIL'}] Verified {ok}/{ok + bad} entries in {sum_path}")
    return bad == 0


def main(argv: Optional[list] = None) -> int:
    parser = argparse.ArgumentParser(description="Generate or verify flat POSIX LF SHA256SUMS.txt.")
    parser.add_argument("--dir", required=True, help="Directory of archive files")
    parser.add_argument("--verify", action="store_true", help="Verify existing SHA256SUMS.txt")
    args = parser.parse_args(argv)
    if args.verify:
        return 0 if verify(args.dir) else 1
    generate(args.dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
