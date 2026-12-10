"""Validation test 3 for fix hydro/drag: drag force on a stationary body.

Runs in.drag_force for two shapes (sphere, 2 x 3 x 4 box under oblique flow)
and eight flow speeds (0 and 0.001 ... 1000 cm/s), then recomputes the drag
independently in Python and compares it with the LAMMPS output.

Checks
  1 inputs:   body volume V and surface area S from compute rigid/local_abrade
              agree with the mesh file (box also with the exact 24 and 52)
  2 formula:  phi, phi_perp, Re, C_D and the force vector agree with the
              Holzer & Sommerfeld (2008) C_D written in its original Re form
              (the code uses the form with Re multiplied out)
  3 direction: the force is parallel to the flow and points the same way
  4 u = 0:    force exactly 0, no NaN
  5 global:   f_water[1-3] equals the force of the (only) body
  plus a check that the Holzer C_D with phi = phi_perp = 1 is the sphere
  formula 24/Re + 3/sqrt(Re) + 0.42

Usage
  python validate_drag_force.py --lmp /path/to/lmp --out /path/to/empty/dir
"""
from pathlib import Path
import argparse
import math
import shutil
import subprocess

HERE = Path(__file__).resolve().parent

# must match in.drag_force
RHO_F = 1.0     # fluid density [g/cm^3]
NU_F = 0.01     # kinematic viscosity [cm^2/s]

SPEEDS = [0.0, 1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3]    # [cm/s]

# data file and flow direction of each shape
SHAPES = {
    'Sphere': (HERE / 'data.Sphere', (1.0, 0.0, 0.0)),
    'Box': (HERE.parent / 'Projected_Area' / 'data.Box', (1.0, 2.0, 3.0)),
}
BOX_VOLUME, BOX_AREA = 24.0, 52.0    # exact values for the 2 x 3 x 4 box

TOL_FORMULA = 1e-10    # same inputs, only the algebraic form differs
TOL_MESH = 1e-9        # mesh file vs rigid/abrade (rotation and offset round-off)


# ---------------------------------------------------------------- helpers

def sub(a, b):
    return [a[k] - b[k] for k in range(3)]


def dot(a, b):
    return sum(a[k] * b[k] for k in range(3))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def norm(a):
    return math.sqrt(dot(a, a))


def rel_diff(actual, expected):
    if actual == expected:
        return 0.0
    return abs(actual - expected) / max(abs(expected), 1e-300)


def check(actual, expected, tolerance, label):
    """Return the relative difference; stop if it is larger than tolerance."""
    if not (math.isfinite(actual) and math.isfinite(expected)):
        raise AssertionError(f'{label}: not finite (LAMMPS {actual}, Python {expected})')
    diff = rel_diff(actual, expected)
    if diff > tolerance:
        raise AssertionError(f'{label}: LAMMPS {actual!r} vs Python {expected!r} '
                             f'(relative difference {diff:.3e} > {tolerance:g})')
    return diff


def read_dump(path):
    """dump local file -> {step: [row, ...]}"""
    lines = path.read_text().splitlines()
    frames, cursor = {}, 0
    while cursor < len(lines):
        if lines[cursor] != 'ITEM: TIMESTEP':
            raise ValueError(f'Unexpected dump header in {path}')
        step, count = int(lines[cursor + 1]), int(lines[cursor + 3])
        frames[step] = [list(map(float, row.split()))
                        for row in lines[cursor + 9:cursor + 9 + count]]
        cursor += 9 + count
    return frames


def read_total(path):
    """fix ave/time file -> {step: [values]}"""
    values = {}
    for line in path.read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        fields = line.split()
        values[int(fields[0])] = list(map(float, fields[1:]))
    return values


def mesh_volume_area(path):
    """Volume and surface area of the triangle mesh in a molecule file
    (Coords section = vertices, Angles section = outward triangles)."""
    sections = ('Coords', 'Types', 'Molecules', 'Diameters', 'Masses', 'Angles')
    coords, triangles, section = {}, [], None
    for line in path.read_text().splitlines():
        line = line.split('#')[0].strip()
        if not line:
            continue
        if line in sections:
            section = line
            continue
        fields = line.split()
        if section == 'Coords':
            coords[int(fields[0])] = list(map(float, fields[1:4]))
        elif section == 'Angles':
            triangles.append(tuple(int(f) for f in fields[2:5]))
    volume = area = 0.0
    for i, j, k in triangles:
        a, b, c = coords[i], coords[j], coords[k]
        volume += dot(a, cross(b, c)) / 6.0
        area += 0.5 * norm(cross(sub(b, a), sub(c, a)))
    return volume, area


# ------------------------------------------------- independent reference

def holzer_cd(re, phi, phi_perp):
    """Holzer & Sommerfeld (2008) C_D in its original form, with phi_parallel
    replaced by phi_perp (as in fix hydro/drag)."""
    return (8.0 / re / math.sqrt(phi_perp) + 16.0 / re / math.sqrt(phi)
            + 3.0 / math.sqrt(re) / phi ** 0.75
            + 0.42 * 10.0 ** (0.4 * (-math.log10(phi)) ** 0.2) / phi_perp)


def reference(volume, area, aperp, flow):
    """Expected d, phi, phi_perp, |u|, Re, C_D and force vector."""
    d = (6.0 * volume / math.pi) ** (1.0 / 3.0)
    phi = math.pi * d * d / area
    phi_perp = 0.25 * math.pi * d * d / aperp
    umag = norm(flow)
    re = umag * d / NU_F
    cd = holzer_cd(re, phi, phi_perp)
    coeff = 0.5 * RHO_F * (0.25 * math.pi * d * d) * cd * umag
    return dict(phi=phi, phi_perp=phi_perp, umag=umag, re=re, cd=cd,
                force=[coeff * u for u in flow])


def check_sphere_limit():
    """phi = phi_perp = 1 must give 24/Re + 3/sqrt(Re) + 0.42."""
    for re in (0.1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5):
        check(holzer_cd(re, 1.0, 1.0), 24.0 / re + 3.0 / math.sqrt(re) + 0.42,
              1e-14, f'sphere limit Re={re:g}')


# ------------------------------------------------------------ one run

def run_case(lmp, out, shape, speed):
    data, direction = SHAPES[shape]
    length = norm(direction)
    flow = [speed * c / length for c in direction]

    directory = out / f'{shape}_u{speed:g}'
    directory.mkdir(parents=True)
    shutil.copy(HERE / 'in.drag_force', directory)
    shutil.copy(data, directory / f'data.{shape}')

    command = [str(lmp), '-in', 'in.drag_force', '-var', 'shape', shape,
               '-var', 'ux', repr(flow[0]), '-var', 'uy', repr(flow[1]),
               '-var', 'uz', repr(flow[2]), '-screen', 'none', '-log', 'log.lammps']
    result = subprocess.run(command, cwd=directory, timeout=60,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0:
        log = directory / 'log.lammps'
        tail = log.read_text().splitlines()[-20:] if log.exists() else []
        raise RuntimeError(f'LAMMPS failed for {directory.name}:\n{result.stdout}\n'
                           + '\n'.join(tail))

    # last step of the run (step 0 has no drag rows)
    step = 2
    drag_rows = read_dump(directory / 'drag.dump')[step]
    body_rows = read_dump(directory / 'body.dump')[step]
    total = read_total(directory / 'total.txt')[step]
    if len(drag_rows) != 1 or len(body_rows) != 1:
        raise AssertionError(f'{directory.name}: expected one body')
    row, (body_id, volume, area) = drag_rows[0], body_rows[0]
    label = f'{shape} u={speed:g}'

    if any(not math.isfinite(v) for v in row + total):
        raise AssertionError(f'{label}: NaN or inf in the output')
    if row[0] != body_id:
        raise AssertionError(f'{label}: body ID {row[0]} vs {body_id}')

    # 1 inputs: rigid/abrade V and S vs mesh file (and exact box values)
    mesh_v, mesh_s = mesh_volume_area(data)
    check(volume, mesh_v, TOL_MESH, f'{label}: volume vs mesh file')
    check(area, mesh_s, TOL_MESH, f'{label}: surface area vs mesh file')
    if shape == 'Box':
        check(volume, BOX_VOLUME, TOL_MESH, f'{label}: volume vs exact')
        check(area, BOX_AREA, TOL_MESH, f'{label}: surface area vs exact')

    phi_expected = math.pi * (6.0 * volume / math.pi) ** (2.0 / 3.0) / area
    worst = check(row[4], phi_expected, TOL_FORMULA, f'{label}: phi')

    # 4 u = 0: only body ID and phi are set, everything else exactly 0
    if speed == 0.0:
        for col in (1, 2, 3, 5, 6, 7, 8, 9):
            if row[col] != 0.0:
                raise AssertionError(f'{label}: column {col + 1} = {row[col]}, expected 0')
        if total != [0.0, 0.0, 0.0]:
            raise AssertionError(f'{label}: global force {total}, expected 0')
        return dict(label=label, re=0.0, cd=0.0, phi=row[4], phi_perp=0.0,
                    aperp=0.0, worst=worst)

    # 2 formula: recompute from V, S (rigid/abrade) and A_perp (hydro/drag)
    aperp = row[6]
    expected = reference(volume, area, aperp, flow)
    for col, key in ((1, 'umag'), (2, 're'), (3, 'cd'), (5, 'phi_perp')):
        worst = max(worst, check(row[col], expected[key], TOL_FORMULA, f'{label}: {key}'))
    force = row[7:10]
    for k in range(3):
        worst = max(worst, check(force[k], expected['force'][k], TOL_FORMULA,
                                 f'{label}: force component {k + 1}'))

    # 3 direction: parallel to the flow, same sense
    if norm(cross(force, flow)) > 1e-12 * norm(force) * norm(flow) or dot(force, flow) <= 0.0:
        raise AssertionError(f'{label}: force {force} not along flow {flow}')

    # 5 global vector = force of the only body (same additions, so exact)
    if total != force:
        raise AssertionError(f'{label}: global force {total} vs body force {force}')

    return dict(label=label, re=row[2], cd=row[3], phi=row[4], phi_perp=row[5],
                aperp=aperp, worst=worst)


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

    check_sphere_limit()
    print('sphere limit: Holzer C_D with phi = phi_perp = 1 equals 24/Re + 3/sqrt(Re) + 0.42')

    print(f'{"case":<16}{"Re":>12}{"C_D":>12}{"phi":>9}{"phi_perp":>10}'
          f'{"A_perp":>9}{"max rel diff":>14}')
    for shape in SHAPES:
        for speed in SPEEDS:
            r = run_case(lmp, out, shape, speed)
            print(f'{r["label"]:<16}{r["re"]:>12.4g}{r["cd"]:>12.4g}{r["phi"]:>9.4f}'
                  f'{r["phi_perp"]:>10.4f}{r["aperp"]:>9.4f}{r["worst"]:>14.2e}')

    print(f'\nAll checks passed ({len(SHAPES) * len(SPEEDS)} runs).')


if __name__ == '__main__':
    main()
