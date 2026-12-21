#!/usr/bin/env python3
"""Split a checked L-bracket mesh into foot and upright physical groups."""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def make(n):
    source = ROOT / f"cases/meshes/l-bracket-{n}x{n}.msh"
    target = ROOT / f"cases/meshes/l-bracket-{n}x{n}-materials.msh"
    lines = source.read_text().splitlines()
    nodes_start = lines.index("$Nodes") + 2
    nodes_end = lines.index("$EndNodes")
    nodes = {int(row.split()[0]): float(row.split()[2])
             for row in lines[nodes_start:nodes_end]}
    names = lines.index("$PhysicalNames")
    if lines[names + 5] != '2 4 "LBracket"':
        raise ValueError("unexpected physical names")
    lines[names + 1] = "5"
    lines[names + 5] = '2 4 "Foot"'
    lines.insert(names + 6, '2 5 "Upright"')
    start, end = lines.index("$Elements") + 2, lines.index("$EndElements")
    for i in range(start, end):
        fields = lines[i].split()
        if fields[1] == "3":
            tags = int(fields[2])
            vertices = list(map(int, fields[3 + tags:]))
            if sum(nodes[node] for node in vertices) / len(vertices) > .4:
                fields[3] = "5"
            lines[i] = " ".join(fields)
    target.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, choices=(20, 40), default=20)
    make(parser.parse_args().n)
