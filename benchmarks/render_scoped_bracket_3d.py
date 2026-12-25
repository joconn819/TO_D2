"""Render the archived 3D bracket exterior from physical cell densities."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/assets/data/scoped-bracket-3d-20261225"


def main():
    with (DATA/"serial.density.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    cells = {(round(float(r["x"])/.05-.5), round(float(r["y"])/.05-.5),
              round(float(r["z"])/.1-.5)): float(r["density"]) for r in rows}
    def project(p):
        x, y, z = p
        return (280+150*(x-y), 70+65*(x+y)-165*z)
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 560 250" role="img" aria-label="Isometric exterior density of the 3D L bracket">',
           '<rect width="560" height="250" rx="12" fill="#f3f6fa"/>']
    faces = []
    for (i,j,k), rho in cells.items():
        x,y,z = i*.05,j*.05,k*.1
        for neighbor, shade, vertices in [
            ((i+1,j,k), .82, [(x+.05,y,z),(x+.05,y+.05,z),(x+.05,y+.05,z+.1),(x+.05,y,z+.1)]),
            ((i,j+1,k), .68, [(x,y+.05,z),(x+.05,y+.05,z),(x+.05,y+.05,z+.1),(x,y+.05,z+.1)]),
            ((i,j,k+1), 1., [(x,y,z+.1),(x+.05,y,z+.1),(x+.05,y+.05,z+.1),(x,y+.05,z+.1)])]:
            if neighbor in cells:
                continue
            points = " ".join(f"{a:.2f},{b:.2f}" for a,b in map(project, vertices))
            color = round((245-205*rho)*shade)
            faces.append((x+y+z, f'<polygon points="{points}" fill="rgb({color},{color},{color})" stroke="#56636d" stroke-width=".35"/>'))
    svg.extend(face for _,face in sorted(faces))
    svg.append('<text x="20" y="24" font-family="sans-serif" font-size="15" fill="#183047">Final 3D density · exterior cells</text></svg>')
    (DATA/"bracket.svg").write_text("\n".join(svg)+"\n")


if __name__ == "__main__":
    main()
