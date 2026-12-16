#!/usr/bin/env python3
"""Work around nvcc/Kokkos 5.3 aggregate initialization in deal.II 9.9."""
import argparse
from pathlib import Path

OLD = """      : n_blocks(1)
      , blocks{src}
    {}"""
NEW = """      : n_blocks(1)
    {
      blocks[0] = src;
    }"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("header", type=Path, help="deal.II portable_matrix_free.h")
    args = parser.parse_args()
    text = args.header.read_text()
    if NEW in text:
        print("Already patched:", args.header)
    elif text.count(OLD) == 1:
        args.header.write_text(text.replace(OLD, NEW))
        print("Patched:", args.header)
    else:
        raise SystemExit("Unrecognized header; inspect the constructor before patching")


if __name__ == "__main__":
    main()
