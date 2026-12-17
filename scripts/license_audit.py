#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Reject GPL/LGPL/AGPL/SSPL and any license outside the simcore allow-list."""

import json
import subprocess
import sys

ALLOWED = {
    "MIT",
    "Apache-2.0",
    "BSD-2-Clause",
    "BSD-3-Clause",
    "MPL-2.0",
    # unicode-ident, pulled in by serde. Not a copyleft license.
    "Unicode-3.0",
    "Unicode-DFS-2016",
}
REJECT = ("GPL", "LGPL", "AGPL", "SSPL", "EUPL")


def split_top(expr: str, op: str) -> list[str]:
    tokens = expr.replace("(", " ( ").replace(")", " ) ").split()
    parts: list[list[str]] = [[]]
    depth = 0
    for tok in tokens:
        if tok == "(":
            depth += 1
            parts[-1].append(tok)
        elif tok == ")":
            depth -= 1
            parts[-1].append(tok)
        elif tok == op and depth == 0:
            parts.append([])
        else:
            parts[-1].append(tok)
    return [" ".join(part).strip() for part in parts if " ".join(part).strip()]


def acceptable(expr: str) -> bool:
    """True when the SPDX expression offers a non-copyleft choice."""
    expr = expr.strip()
    if not expr:
        return False
    or_parts = split_top(expr, "OR")
    if len(or_parts) > 1:
        return any(acceptable(part) for part in or_parts)
    and_parts = split_top(expr, "AND")
    if len(and_parts) > 1:
        return all(acceptable(part) for part in and_parts)
    if expr.startswith("(") and expr.endswith(")") and expr.count("(") == expr.count(")"):
        return acceptable(expr[1:-1].strip())
    if " WITH " in expr:
        base, exception = expr.split(" WITH ", 1)
        if any(word in exception.upper() for word in REJECT):
            return False
        return acceptable(base.strip())
    if "/" in expr and " " not in expr:
        return any(acceptable(part) for part in expr.split("/"))
    return expr in ALLOWED


def main() -> int:
    raw = subprocess.check_output(
        ["cargo", "metadata", "--format-version", "1", "--locked"],
        text=True,
    )
    meta = json.loads(raw)
    bad = []
    for pkg in meta["packages"]:
        lic = pkg.get("license")
        name = f"{pkg['name']} {pkg['version']}"
        if not lic:
            bad.append(f"{name}: missing license")
            continue
        if not acceptable(lic):
            bad.append(f"{name}: {lic}")
    if bad:
        print("license audit failed:")
        for line in bad:
            print(f"  {line}")
        return 1
    print(f"license audit ok ({len(meta['packages'])} crates)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
