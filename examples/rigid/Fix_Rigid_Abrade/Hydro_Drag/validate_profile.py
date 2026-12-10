"""Validation test 9 for fix hydro/drag: drag in a velocity profile (flow table).

Writes a flow table, runs in.drag_profile (seven stationary gravels at
different heights y, oblique flow direction in the horizontal xz plane) and checks

  1 speed:    |u_rel| of each body equals the table speed linearly
              interpolated in Python at the body's COM height (0 below the
              first table height, the last speed above the last height)
  2 force:    the drag force vector equals the Holzer & Sommerfeld drag of
              test 3 (validate_drag_force.reference) for that fluid velocity
  3 MPI:      the same run on 4 processes gives the same rows
  4 errors:   bad tables and a zero direction stop LAMMPS with the expected
              message

Usage
  python validate_profile.py --lmp /path/to/lmp --out /path/to/empty/dir [--mpirun mpirun]
"""
from pathlib import Path
import argparse
import math
import shutil
import subprocess

from validate_drag_force import check, read_dump, reference

HERE = Path(__file__).resolve().parent

# flow table: heights [cm] and fluid speeds [cm/s]
Y_TABLE = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
U_TABLE = [0.0, 30.0, 45.0, 62.0, 80.0, 98.0, 115.0]
DIRECTION = (0.6, 0.0, 0.8)    # dir 3 4 (dx dz) in in.drag_profile, normalized

TOL = 1e-10


def write_table(path, rows):
    path.write_text('# y (cm)   u (cm/s)\n\n' + ''.join(f'{r}\n' for r in rows))


def table_speed(y):
    """Linear interpolation in the table, written independently of the C++ code."""
    if y < Y_TABLE[0]:
        return 0.0
    if y >= Y_TABLE[-1]:
        return U_TABLE[-1]
    for i in range(1, len(Y_TABLE)):
        if y < Y_TABLE[i]:
            w = (y - Y_TABLE[i - 1]) / (Y_TABLE[i] - Y_TABLE[i - 1])
            return U_TABLE[i - 1] + w * (U_TABLE[i] - U_TABLE[i - 1])


def run(command, directory, variables=()):
    """Run in.drag_profile in directory; return (returncode, log text)."""
    shutil.copy(HERE / 'in.drag_profile', directory)
    shutil.copy(HERE / 'data.Gravel_01', directory)
    args = [str(c) for c in command] + ['-in', 'in.drag_profile', '-screen', 'none',
                                        '-log', 'log.lammps']
    for name, value in variables:
        args += ['-var', name, value]
    result = subprocess.run(args, cwd=directory, timeout=120,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log = directory / 'log.lammps'
    return result.returncode, result.stdout + (log.read_text() if log.exists() else '')


def rows_by_id(directory, step):
    drag = {row[0]: row for row in read_dump(directory / 'drag.dump')[step]}
    body = {row[0]: row for row in read_dump(directory / 'body.dump')[step]}
    if sorted(drag) != sorted(body) or len(drag) != 7:
        raise AssertionError(f'{directory.name}: body IDs {sorted(drag)} vs {sorted(body)}')
    return drag, body


def check_profile(directory):
    """Checks 1 and 2 at the last step; returns the drag rows."""
    drag, body = rows_by_id(directory, 2)
    print(f'{"body":>6}{"y_COM":>10}{"u table":>10}{"|u_rel|":>10}{"|F|":>12}{"max rel diff":>14}')
    regions = set()
    for body_id in sorted(drag):
        row = drag[body_id]
        _, _, y, _, volume, area = body[body_id]
        speed = table_speed(y)
        regions.add('below' if y < Y_TABLE[0] else 'above' if y >= Y_TABLE[-1] else 'inside')
        label = f'body {body_id:g} (y = {y:.4f})'
        if any(not math.isfinite(v) for v in row):
            raise AssertionError(f'{label}: NaN or inf in the output')

        if speed == 0.0:
            # below the table: no relative flow, so no drag
            if row[1] != 0.0 or row[7:10] != [0.0, 0.0, 0.0]:
                raise AssertionError(f'{label}: expected |u_rel| = 0 and no force, got {row}')
            worst = 0.0
        else:
            worst = check(row[1], speed, TOL, f'{label}: |u_rel|')
            expected = reference(volume, area, row[6], [speed * c for c in DIRECTION])
            for k in range(3):
                worst = max(worst, check(row[7 + k], expected['force'][k], TOL,
                                         f'{label}: force component {k + 1}'))
        force = math.sqrt(sum(f * f for f in row[7:10]))
        print(f'{body_id:>6g}{y:>10.4f}{speed:>10.4f}{row[1]:>10.4f}{force:>12.5g}{worst:>14.2e}')

    if regions != {'below', 'inside', 'above'}:
        raise AssertionError(f'bodies do not cover all table regions: {regions}')
    return drag


ERROR_CASES = [
    # (name, table rows or None for no file, variables, expected message)
    ('decreasing', ['0.0 0.0', '1.0 10.0', '0.5 20.0'], [], 'heights must be increasing'),
    ('equal', ['0.0 0.0', '1.0 10.0', '1.0 20.0'], [], 'heights must be increasing'),
    ('one_line', ['0.0 0.0'], [], 'must have at least two lines'),
    ('three_columns', ['0.0 0.0', '1.0 10.0 5.0'], [], 'expected two numbers'),
    ('not_a_number', ['0.0 0.0', '1.0 abc'], [], 'cannot read flow table'),
    ('missing_file', None, [], 'cannot read flow table'),
    ('zero_direction', ['0.0 0.0', '1.0 10.0'], [('dx', '0'), ('dz', '0')], 'must not be 0 0'),
]


def check_errors(lmp, out):
    for name, rows, variables, message in ERROR_CASES:
        directory = out / f'error_{name}'
        directory.mkdir()
        if rows is not None:
            write_table(directory / 'profile.txt', rows)
        code, text = run([lmp], directory, variables)
        if code == 0 or message not in text:
            raise AssertionError(f'error case {name}: exit code {code}, '
                                 f'expected message "{message}" not found')
        print(f'error case {name:<16} stops with "{message}"')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--lmp', type=Path, required=True, help='LAMMPS executable')
    parser.add_argument('--out', type=Path, required=True, help='empty output directory')
    parser.add_argument('--mpirun', default='mpirun', help='MPI launcher')
    args = parser.parse_args()

    lmp = args.lmp.resolve()
    out = args.out.resolve()
    if out.exists() and any(out.iterdir()):
        parser.error(f'{out} is not empty')
    out.mkdir(parents=True, exist_ok=True)
    table = [f'{y!r} {u!r}' for y, u in zip(Y_TABLE, U_TABLE)]

    # 1, 2 serial run
    serial = out / 'serial'
    serial.mkdir()
    write_table(serial / 'profile.txt', table)
    code, text = run([lmp], serial)
    if code != 0:
        raise RuntimeError(f'LAMMPS failed (serial):\n{text[-3000:]}')
    rows = check_profile(serial)

    # 3 the same run on 4 processes
    parallel = out / 'mpi4'
    parallel.mkdir()
    write_table(parallel / 'profile.txt', table)
    code, text = run([args.mpirun, '-np', '4', lmp], parallel)
    if code != 0:
        raise RuntimeError(f'LAMMPS failed (4 procs):\n{text[-3000:]}')
    rows4, _ = rows_by_id(parallel, 2)
    for body_id, row in rows.items():
        for k, (a, b) in enumerate(zip(rows4[body_id], row)):
            check(a, b, 1e-12, f'4 procs vs serial, body {body_id:g} column {k + 1}')
    print('4 processes: same rows as serial')

    # 4 error cases
    check_errors(lmp, out)

    print('\nAll checks passed.')


if __name__ == '__main__':
    main()
