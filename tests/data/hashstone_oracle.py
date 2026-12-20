#!/usr/bin/env python3
"""CLI oracle around the vendored bip-p521-schnorr reference.py."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

REF = Path(__file__).with_name("hashstone_reference.py")
SPEC = importlib.util.spec_from_file_location("hashstone_reference", REF)
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def unhex(text: str) -> bytes:
    if text == "-":
        return b""
    return bytes.fromhex(text)


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: hashstone_oracle.py pubkey|sign|verify ...")
    cmd = sys.argv[1]
    if cmd == "pubkey":
        sk = unhex(sys.argv[2])
        print(MOD.pubkey_gen(sk).hex())
        return
    if cmd == "sign":
        msg = unhex(sys.argv[2])
        sk = unhex(sys.argv[3])
        aux = unhex(sys.argv[4])
        print(MOD.sign(msg, sk, aux).hex())
        return
    if cmd == "verify":
        msg = unhex(sys.argv[2])
        pk = unhex(sys.argv[3])
        sig = unhex(sys.argv[4])
        print("true" if MOD.verify(msg, pk, sig) else "false")
        return
    raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
