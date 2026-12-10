"""MPI test for fix hydro/drag: the same run on several processor layouts.

Runs in.drag_mpi (six gravels, most of them across subdomain boundaries; two
collide, abrade and remesh; one body changes owner) on the layouts in CASES:
regular grids, a grid with an empty process, a grid whose cuts move during
the run (balance shift + fix balance), and a grid where the surface atoms are
ghosted far enough to cover whole bodies. Checks:

1  every run finishes (fix hydro/drag stops with an error if any surface atom
   of a body is not collected, so finishing means no atom was lost)
2  every output step has one drag row per body, the same bodies as serial
3  steps 1-5, all bodies: A_perp, phi_perp, C_D, |u_rel| and the drag force
   agree with serial to TOL (only round-off: sums over atoms are done in a
   different order on different layouts)
4  all output steps, bodies that never touch another body (abraded volume 0
   in the serial run; this includes the bodies across the periodic face,
   across y = 0, and the one that changes owner): the same quantities agree
   with serial to TOL
   the two colliding bodies are only reported after step 5: the contact
   amplifies round-off exponentially, in rigid/abrade itself (a control run
   of this input without fix hydro/drag, 1 vs 2 processes, gives the same
   growth: velocity differences 2e-12 at step 4000, 1e-6 at 6000, 8e-5 at
   15000), so their late differences say nothing about the drag
5  remesh happened (fewer atoms at the end than at the start of the serial
   run, so the point count check of fix hydro/drag ran after atoms were
   removed); whether the atom count matches serial at every thermo step is
   reported (remesh is a threshold, so round-off could in principle shift it)
6  the test really needs the exchange: at step 0, on every regular grid with
   the default ghost cutoff, some surface atoms lie farther outside the
   subdomain of their body's owner than the surface ghost cutoff, so the
   owner cannot see them as ghosts (with cut1 = 5 there are none, and the
   results must still agree); on the 2x2x2 grid at least one body changes
   owner; the 1x1x8 grid has a process without atoms
7  independent geometry check, on every run (serial included), independent of
   the other runs, so it also covers the colliding bodies after step 5:
   A_perp is recomputed in Python from that run's own atom centres (dump
   atoms: minimum image relative to the COM atom, projected onto the plane
   perpendicular to the drag force, which is parallel to u_rel; monotone-chain
   hull; A + P r + pi r^2) and must agree to TOL_GEOM; only at output steps
   where the body did not abrade (abraded volume unchanged since the step
   before; abrasion moves the atoms after the drag is computed)

Usage
  python validate_mpi.py --lmp /path/to/lmp --out /path/to/empty/dir [--mpirun mpirun]
"""
from pathlib import Path
import argparse
import math
import re
import shutil
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
FILES = ['in.drag_mpi', 'data.Gravel_01', 'data.Gravel_06']

# label, processor grid, layout (grid / shift), ghost cutoff of the surface atoms
CASES = [
    ('serial', (1, 1, 1), 'grid', 0.0),
    ('2x1x1', (2, 1, 1), 'grid', 0.0),
    ('3x1x1', (3, 1, 1), 'grid', 0.0),
    ('2x2x1', (2, 2, 1), 'grid', 0.0),
    ('2x2x2', (2, 2, 2), 'grid', 0.0),
    ('1x1x8', (1, 1, 8), 'grid', 0.0),        # slabs 1 cm thick, the top one empty
    ('shift', (2, 2, 2), 'shift', 0.0),       # balance shift + fix balance every 500 steps
    ('cut1=5', (2, 2, 2), 'grid', 5.0),       # whole bodies ghosted
]
NSTEPS = 15000
NBODY = 6
BOX = (-4.0, 4.0)     # must match in.drag_mpi (cubic, periodic)

TOL = 1e-12
TOL_GEOM = 1e-10

# drag dump columns: 0 id, 1 |u|, 2 Re, 3 C_D, 4 phi, 5 phi_perp, 6 A_perp, 7-9 F
SCALARS = {'|u_rel|': 1, 'C_D': 3, 'phi_perp': 5, 'A_perp': 6}
# body dump columns: 0 id, 1-3 v, 4 volume, 5 abraded volume
# atoms dump columns: 0 id, 1 mol, 2 type, 3 proc, 4-6 x, 7 radius


def read_local_dump(path):
    """{step: {id: row}} from a dump local file."""
    frames = {}
    lines = Path(path).read_text().splitlines()
    k = 0
    while k < len(lines):
        assert lines[k].startswith('ITEM: TIMESTEP'), lines[k]
        step = int(lines[k + 1])
        n = int(lines[k + 3])
        rows = {}
        for line in lines[k + 9:k + 9 + n]:
            v = [float(s) for s in line.split()]
            body = int(v[0])
            assert body not in rows, f'{path}: body {body} twice at step {step}'
            rows[body] = np.array(v)
        frames[step] = rows
        k += 9 + n
    return frames


def read_atoms_dump(path):
    """{step: array of id mol type proc x y z radius}, rows sorted by id."""
    frames = {}
    lines = Path(path).read_text().splitlines()
    k = 0
    while k < len(lines):
        step = int(lines[k + 1])
        n = int(lines[k + 3])
        frames[step] = np.array([[float(s) for s in line.split()]
                                 for line in lines[k + 9:k + 9 + n]])
        k += 9 + n
    return frames


def read_log(path):
    """thermo {step: natoms}, neighbor cutoff, number of bodies"""
    text = Path(path).read_text()
    atoms = {}
    block = re.search(r'^\s*Step\s+Atoms.*?\n(.*?)^Loop time', text, re.S | re.M)
    for line in block.group(1).splitlines():
        v = line.split()
        if len(v) >= 2 and v[0].isdigit():
            atoms[int(v[0])] = int(v[1])
    cutoff = float(re.search(r'master list distance cutoff = (\S+)', text).group(1))
    nbody = int(re.search(r'(\d+) rigid bodies with', text).group(1))
    return atoms, cutoff, nbody


def run(lmp, mpirun, out, label, grid, layout, cut1, nsteps):
    px, py, pz = grid
    n = px * py * pz
    directory = out / label.replace('=', '')
    directory.mkdir(parents=True)
    for f in FILES:
        shutil.copy(HERE / f, directory)
    command = [mpirun, '-np', str(n), str(lmp), '-in', 'in.drag_mpi', '-log', 'log.lammps',
               '-var', 'px', str(px), '-var', 'py', str(py), '-var', 'pz', str(pz),
               '-var', 'nsteps', str(nsteps), '-var', 'layout', layout,
               '-var', 'cut1', str(cut1)]
    result = subprocess.run(command, cwd=directory, timeout=3600,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (directory / 'screen.txt').write_text(result.stdout)
    if result.returncode != 0 or 'ERROR' in result.stdout:
        tail = '\n'.join(result.stdout.splitlines()[-15:])
        raise SystemExit(f'LAMMPS failed on {label}:\n{tail}')
    return directory


def periodic_box_distance(p, lo, hi, length):
    """distance from point p to the box [lo, hi] (per dimension), periodic"""
    d2 = 0.0
    for k in range(3):
        best = min(max(lo[k] - (p[k] + s), 0.0, (p[k] + s) - hi[k])
                   for s in (-length, 0.0, length))
        d2 += best * best
    return d2 ** 0.5


def beyond_ghost_cutoff(atoms, grid, cutoff):
    """number of surface atoms farther than cutoff outside the subdomain of the
    process that owns their body (the process holding the COM atom), and the
    number of bodies on more than one process; regular grids only: the owner's
    subdomain is the grid cell that contains the COM atom, so no rank-to-cell
    map is needed"""
    lo0, hi0 = BOX
    length = hi0 - lo0
    width = [length / g for g in grid]
    count = 0
    straddle = 0
    for mol in np.unique(atoms[:, 1]):
        body = atoms[atoms[:, 1] == mol]
        com = body[body[:, 2] == 4]
        assert len(com) == 1
        com = com[0]
        cell = [min(int((com[4 + k] - lo0) // width[k]), grid[k] - 1) for k in range(3)]
        lo = [lo0 + cell[k] * width[k] for k in range(3)]
        hi = [lo[k] + width[k] for k in range(3)]
        others = body[(body[:, 3] != com[3]) & (body[:, 2] != 4)]
        if len(others):
            straddle += 1
        for a in others:
            if periodic_box_distance(a[4:7], lo, hi, length) > cutoff:
                count += 1
    return count, straddle


def straddling(atoms):
    """number of bodies whose atoms are on more than one process"""
    return sum(len(np.unique(atoms[atoms[:, 1] == mol][:, 3])) > 1
               for mol in np.unique(atoms[:, 1]))


def owners(atoms):
    """{mol: proc of its COM atom}"""
    return {int(a[1]): int(a[3]) for a in atoms if a[2] == 4}


def hull_area_perimeter(points):
    """2d convex hull (monotone chain) -> area, perimeter"""
    pts = sorted(set(map(tuple, points)))

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0.0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0.0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    area = 0.0
    perimeter = 0.0
    for i in range(len(hull)):
        x0, y0 = hull[i]
        x1, y1 = hull[(i + 1) % len(hull)]
        area += x0 * y1 - x1 * y0
        perimeter += math.hypot(x1 - x0, y1 - y0)
    return 0.5 * abs(area), perimeter


def aperp_from_atoms(atoms, comid, force):
    """A_perp of the body with COM atom comid from the atom centres"""
    length = BOX[1] - BOX[0]
    com = atoms[atoms[:, 0] == comid][0]
    body = atoms[(atoms[:, 1] == com[1]) & (atoms[:, 2] != 4)]
    rel = body[:, 4:7] - com[4:7]
    rel -= length * np.round(rel / length)
    d = force / np.linalg.norm(force)
    a = np.array([1.0, 0.0, 0.0]) if abs(d[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = a - np.dot(a, d) * d
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(d, e1)
    area, perimeter = hull_area_perimeter(np.column_stack((rel @ e1, rel @ e2)))
    r = body[:, 7].max()
    return area + perimeter * r + math.pi * r * r


def geometry_check(res, steps, colliding):
    """worst relative difference of A_perp from the atom centres; number of
    checked (body, step) pairs; number of those for colliding bodies after step 5"""
    worst = 0.0
    checked = 0
    checked_colliding_late = 0
    for s in steps:
        atoms = res['atoms_dump'][s]
        for comid, row in res['drag'][s].items():
            before, now = res['body'].get(s - 1, {}).get(comid), res['body'][s][comid]
            if before is None or before[5] != now[5]:
                continue                        # abraded at this step
            force = row[7:10]
            if not np.linalg.norm(force) > 0.0:
                continue
            worst = max(worst, rel_diff(aperp_from_atoms(atoms, comid, force), row[6]))
            checked += 1
            if comid in colliding and s > 5:
                checked_colliding_late += 1
    return worst, checked, checked_colliding_late


def rel_diff(a, b):
    scale = max(abs(a), abs(b))
    return 0.0 if scale == 0.0 else abs(a - b) / scale


def compare(ref, test, bodies):
    """max relative difference of the scalars and of the force vector, over bodies"""
    worst = {name: 0.0 for name in SCALARS}
    worst['F'] = 0.0
    for body in bodies:
        r, t = ref[body], test[body]
        for name, col in SCALARS.items():
            worst[name] = max(worst[name], rel_diff(r[col], t[col]))
        fr, ft = r[7:10], t[7:10]
        scale = max(np.linalg.norm(fr), np.linalg.norm(ft))
        if scale > 0.0:
            worst['F'] = max(worst['F'], np.linalg.norm(fr - ft) / scale)
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--lmp', type=Path, required=True, help='LAMMPS executable')
    parser.add_argument('--out', type=Path, required=True, help='empty output directory')
    parser.add_argument('--mpirun', default='mpirun', help='MPI launcher')
    parser.add_argument('--nsteps', type=int, default=NSTEPS)
    args = parser.parse_args()
    lmp = args.lmp.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)

    failures = []
    results = {}
    for label, grid, layout, cut1 in CASES:
        directory = run(lmp, args.mpirun, out, label, grid, layout, cut1, args.nsteps)
        atoms, cutoff, nbody = read_log(directory / 'log.lammps')
        results[label] = {
            'drag': read_local_dump(directory / 'drag.dump'),
            'body': read_local_dump(directory / 'body.dump'),
            'atoms_dump': read_atoms_dump(directory / 'atoms.dump'),
            'natoms': atoms,
            'ghost_cutoff': max(cutoff, cut1),
            'nbody': nbody,
        }
        print(f'{label}: finished')

    ref = results['serial']
    if ref['nbody'] != NBODY:
        failures.append(f'serial run has {ref["nbody"]} bodies, expected {NBODY}')
    steps = sorted(s for s, rows in ref['drag'].items() if rows)
    early = [s for s in steps if s <= 5]
    print(f'\ncompared output steps: {len(steps)} ({steps[0]} ... {steps[-1]}), '
          f'early steps {early}')

    # bodies that never touched another body: abraded volume stays 0 in the
    # serial run
    allbodies = sorted(ref['drag'][steps[0]])
    abraded = {b for s in ref['body'] for b, row in ref['body'][s].items() if row[5] != 0.0}
    free = [b for b in allbodies if b not in abraded]
    colliding = [b for b in allbodies if b in abraded]
    print(f'bodies (COM atom IDs) without contact: {free}, colliding: {colliding}')
    if len(colliding) != 2:
        failures.append(f'expected 2 colliding bodies, found {colliding}')

    # 5. remesh happened
    natoms0 = ref['natoms']
    first, last = natoms0[min(natoms0)], natoms0[max(natoms0)]
    print(f'serial: atoms {first} -> {last}')
    if not last < first:
        failures.append('no remesh in the serial run (atom count did not drop)')

    print('\nmax relative difference from serial (A_perp, phi_perp, C_D, |u_rel|, F);'
          '\ngeometry: A_perp vs the hull of the run\'s own atom centres')
    print(f'{"case":>7} {"steps 1-5":>10} {"no contact":>11} {"colliding":>10} '
          f'{"same remesh":>12} {"straddling":>11} {"beyond ghost":>13} '
          f'{"owner changes":>14} {"empty procs":>12} {"geometry":>9} {"checked":>12}')
    for label, grid, layout, cut1 in CASES:
        res = results[label]
        nprocs = grid[0] * grid[1] * grid[2]

        # 7. independent geometry check (every run)
        geo_worst, checked, checked_late = geometry_check(res, steps, colliding)
        if geo_worst > TOL_GEOM:
            failures.append(f'{label}: A_perp differs from the atom hull by {geo_worst:.2e}')
        if checked_late == 0:
            failures.append(f'{label}: no geometry check of the colliding bodies after step 5')

        frames = res['atoms_dump']
        s0, s1 = min(frames), max(frames)
        if label == 'serial':
            print(f'{label:>7} {"":>10} {"":>11} {"":>10} {"":>12} {"":>11} {"":>13} '
                  f'{"":>14} {"":>12} {geo_worst:9.1e} {checked:>5d} ({checked_late:>3d})')
            continue

        # 2. same bodies at every step
        for s in steps:
            if set(res['drag'].get(s, {})) != set(ref['drag'][s]):
                failures.append(f'{label}: different bodies at step {s}')
                break

        # 3, 4. drag agrees with serial
        early_worst = free_worst = colliding_worst = 0.0
        free_where = None
        for s in steps:
            if s in early:
                w = compare(ref['drag'][s], res['drag'][s], allbodies)
                early_worst = max(early_worst, max(w.values()))
            w = compare(ref['drag'][s], res['drag'][s], free)
            if max(w.values()) > free_worst:
                free_worst, free_where = max(w.values()), (s, max(w, key=w.get))
            w = compare(ref['drag'][s], res['drag'][s], colliding)
            colliding_worst = max(colliding_worst, max(w.values()))
        if early_worst > TOL:
            failures.append(f'{label}: steps 1-5 differ from serial by {early_worst:.2e}')
        if free_worst > TOL:
            failures.append(f'{label}: bodies without contact differ from serial by '
                            f'{free_worst:.2e} (step {free_where[0]}, {free_where[1]})')

        # 5. atom count at every thermo step (reported only)
        same_remesh = 'yes' if res['natoms'] == natoms0 else 'no'

        # 6. atoms out of the owner's ghost reach (regular grids), owner
        #    changes, empty processes
        if layout == 'grid':
            beyond, straddle = beyond_ghost_cutoff(frames[s0], grid, res['ghost_cutoff'])
            if cut1 == 0.0 and beyond == 0:
                failures.append(f'{label}: no surface atom beyond the ghost cutoff of its owner')
            beyond = str(beyond)
        else:
            beyond, straddle = 'n/a', straddling(frames[s0])
        o0, o1 = owners(frames[s0]), owners(frames[s1])
        changed = sorted(m for m in o0 if o0[m] != o1.get(m))
        if label == '2x2x2' and not changed:
            failures.append('2x2x2: no body changed owner')
        empty = nprocs - len(np.unique(frames[s0][:, 3]))
        if label == '1x1x8' and empty == 0:
            failures.append('1x1x8: no process without atoms')

        print(f'{label:>7} {early_worst:10.1e} {free_worst:11.1e} {colliding_worst:10.1e} '
              f'{same_remesh:>12} {straddle:>7d} / {NBODY} {beyond:>13} {str(changed):>14} '
              f'{empty:>12d} {geo_worst:9.1e} {checked:>5d} ({checked_late:>3d})')

    print('\nchecked = (body, step) pairs in the geometry check (in brackets: colliding '
          'bodies after step 5)')
    print(f'tolerances: {TOL:g} vs serial (colliding bodies after step 5: reported only), '
          f'{TOL_GEOM:g} geometry')
    if failures:
        print('\nFAILED:')
        for f in failures:
            print('  ' + f)
        raise SystemExit(1)
    print('\nAll checks passed.')


if __name__ == '__main__':
    main()
