"""Validation test 2 for fix hydro/drag: projected area A_perp.

Runs in.drag_aperp for a stationary body in several shapes, orientations and
flow directions, and checks A_perp from hydro/drag against an independent
Python calculation.

Checks
  1 hull:     a Python convex hull (Andrew's monotone chain) of the projected
              atom centres has the same area as compute projected/area (Qhull)
  2 A_perp:   hydro/drag A_perp = A + P*r + pi*r^2 with the Python hull area A,
              perimeter P and the atom radius r
  3 analytic: for the 2 x 3 x 4 box seen along x, y or z, A_perp equals the
              exact value: with offset the corners (+-1, +-1.5, +-2) move
              inwards by r along their radius, so the edges shrink by the factor
              s = 1 - r/|corner| and A_perp = L1*L2*s^2 + 2*(L1 + L2)*s*r + pi*r^2
Printed for information, not checked:
  phi_perp   transverse sphericity (exact cube seen face-on: 1.209, the cube's
             sphericity phi is 0.806; exact sphere: 1)
  A_mesh     projected area of the template mesh itself: hull of the atom
             centres moved back outwards by r along their radius (this undoes
             offset exactly; all shapes here are convex, so the hull is the
             exact outline)
  ratio      A_perp / A_mesh: how much the A + P*r + pi*r^2 model over-counts

Usage
  python validate_aperp.py --lmp /path/to/lmp --out /path/to/empty/dir
"""
from pathlib import Path
import argparse
import math
import shutil
import subprocess

HERE = Path(__file__).resolve().parent

DATA = {
    'Sphere': HERE / 'data.Sphere',
    'Box': HERE.parent / 'Projected_Area' / 'data.Box',
    'Cube': HERE.parent / 'Body_Gravity_Fall' / 'data.Cube',
}

# shape, flow direction, rotation (angle in degrees, axis), exact box edges
# seen along the flow (None if there is no simple exact value)
CASES = [
    ('Box', (1, 0, 0), (0, (0, 0, 1)), (3.0, 4.0)),
    ('Box', (0, 1, 0), (0, (0, 0, 1)), (2.0, 4.0)),
    ('Box', (0, 0, 1), (0, (0, 0, 1)), (2.0, 3.0)),
    ('Box', (-1, 0, 0), (0, (0, 0, 1)), (3.0, 4.0)),
    ('Box', (1, 1, 1), (0, (0, 0, 1)), None),
    ('Box', (1, 2, 3), (0, (0, 0, 1)), None),
    ('Box', (1, 0, 0), (30, (1, 1, 0)), None),
    ('Box', (1, 2, 3), (30, (1, 1, 0)), None),
    ('Sphere', (1, 0, 0), (0, (0, 0, 1)), None),
    ('Sphere', (1, 2, 3), (0, (0, 0, 1)), None),
    ('Cube', (1, 0, 0), (0, (0, 0, 1)), None),
    ('Cube', (1, 1, 1), (0, (0, 0, 1)), None),
    ('Cube', (1, 2, 3), (0, (0, 0, 1)), None),
]

BOX_CORNER = math.sqrt(1.0 ** 2 + 1.5 ** 2 + 2.0 ** 2)    # |corner| of the box
TOL = 1e-10


# ---------------------------------------------------------------- helpers

def dot(a, b):
    return sum(a[k] * b[k] for k in range(3))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def normalised(a):
    length = math.sqrt(dot(a, a))
    return [x / length for x in a]


def check(actual, expected, label):
    diff = abs(actual - expected) / abs(expected)
    if not diff <= TOL:
        raise AssertionError(f'{label}: LAMMPS {actual!r} vs Python {expected!r} '
                             f'(relative difference {diff:.3e} > {TOL:g})')
    return diff


def read_frame(path, step):
    """rows of one step of a dump (local or custom) file"""
    lines = path.read_text().splitlines()
    cursor = 0
    while cursor < len(lines):
        count = int(lines[cursor + 3])
        if int(lines[cursor + 1]) == step:
            return [list(map(float, row.split())) for row in lines[cursor + 9:cursor + 9 + count]]
        cursor += 9 + count
    raise ValueError(f'step {step} not found in {path}')


def plane_basis(direction):
    """two unit vectors perpendicular to direction and to each other"""
    n = normalised(direction)
    helper = [0.0, 0.0, 0.0]
    helper[min(range(3), key=lambda k: abs(n[k]))] = 1.0
    e1 = normalised(cross(n, helper))
    return e1, cross(n, e1)


def hull_area_perimeter(points):
    """convex hull of 2d points (Andrew's monotone chain) -> area, perimeter"""
    points = sorted(set(points))

    def turn(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in points:
        while len(lower) >= 2 and turn(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(points):
        while len(upper) >= 2 and turn(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]

    area = perimeter = 0.0
    for i, p in enumerate(hull):
        q = hull[(i + 1) % len(hull)]
        area += p[0] * q[1] - q[0] * p[1]
        perimeter += math.hypot(q[0] - p[0], q[1] - p[1])
    return 0.5 * area, perimeter


# ------------------------------------------------------------ one run

def run_case(lmp, out, index, case):
    shape, direction, (angle, axis), edges = case
    directory = out / f'{index:02d}_{shape}'
    directory.mkdir(parents=True)
    shutil.copy(HERE / 'in.drag_aperp', directory)
    shutil.copy(DATA[shape], directory / f'data.{shape}')

    variables = dict(shape=shape, ux=direction[0], uy=direction[1], uz=direction[2],
                     angle=angle, rx=axis[0], ry=axis[1], rz=axis[2])
    command = [str(lmp), '-in', 'in.drag_aperp', '-screen', 'none', '-log', 'log.lammps']
    for name, value in variables.items():
        command += ['-var', name, str(value)]
    result = subprocess.run(command, cwd=directory, timeout=60,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0:
        log = directory / 'log.lammps'
        tail = log.read_text().splitlines()[-20:] if log.exists() else []
        raise RuntimeError(f'LAMMPS failed for {directory.name}:\n{result.stdout}\n'
                           + '\n'.join(tail))

    step = 2
    (drag,) = read_frame(directory / 'drag.dump', step)
    (hull,) = read_frame(directory / 'hull.dump', step)
    atoms = read_frame(directory / 'atoms.dump', step)
    aperp, phi_perp = drag[6], drag[5]
    label = f'{shape} u=({direction[0]},{direction[1]},{direction[2]}) rot {angle}'

    # atom centres relative to the COM atom (atom 1), without the COM atom
    com = next(row[2:5] for row in atoms if row[0] == 1)
    surface = [row for row in atoms if row[0] != 1]
    r = max(row[5] for row in surface)

    # 1 Python hull of the projected centres vs compute projected/area
    e1, e2 = plane_basis(direction)
    points = []
    for row in surface:
        x = [row[2 + k] - com[k] for k in range(3)]
        points.append((dot(x, e1), dot(x, e2)))
    area, perimeter = hull_area_perimeter(points)
    worst = check(hull[1], area, f'{label}: hull area (compute projected/area)')

    # 2 A_perp = A + P*r + pi*r^2
    worst = max(worst, check(aperp, area + perimeter * r + math.pi * r * r,
                             f'{label}: A_perp'))

    # 3 exact value for the box seen along an axis
    if edges is not None:
        s = 1.0 - r / BOX_CORNER
        l1, l2 = edges
        exact = l1 * l2 * s * s + 2.0 * (l1 + l2) * s * r + math.pi * r * r
        worst = max(worst, check(aperp, exact, f'{label}: A_perp exact'))

    # information: projected area of the template mesh (offset undone)
    mesh_points = []
    for row in surface:
        x = [row[2 + k] - com[k] for k in range(3)]
        grow = 1.0 + row[5] / math.sqrt(dot(x, x))
        mesh_points.append((grow * dot(x, e1), grow * dot(x, e2)))
    mesh_area, _ = hull_area_perimeter(mesh_points)

    return label, aperp, phi_perp, mesh_area, edges is not None, worst


# ------------------------------------------------------------------ main

def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--lmp', type=Path, required=True, help='LAMMPS executable')
    parser.add_argument('--out', type=Path, required=True,
                        help='output directory (must not exist or be empty)')
    args = parser.parse_args()

    lmp = args.lmp.resolve()
    out = args.out.resolve()
    if out.exists() and any(out.iterdir()):
        parser.error(f'{out} is not empty')
    out.mkdir(parents=True, exist_ok=True)

    print(f'{"case":<32}{"A_perp":>11}{"phi_perp":>10}{"exact":>7}{"max rel diff":>14}'
          f'{"A_mesh":>11}{"ratio":>8}')
    for index, case in enumerate(CASES):
        label, aperp, phi_perp, mesh_area, exact, worst = run_case(lmp, out, index, case)
        print(f'{label:<32}{aperp:>11.6f}{phi_perp:>10.4f}{"yes" if exact else "":>7}'
              f'{worst:>14.2e}{mesh_area:>11.6f}{aperp / mesh_area:>8.4f}')

    print(f'\nAll checks passed ({len(CASES)} runs).')


if __name__ == '__main__':
    main()
