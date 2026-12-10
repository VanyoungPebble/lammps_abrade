"""Validation test 10 for fix hydro/drag: shear lift (Wiberg & Smith 1985).

Writes a flow table, runs in.drag_lift and checks the lift against an
independent Python recomputation written in the original vector form
  F_L = 1/2 rho C_L (pi d^2/4) (|u_T - v|^2 - |u_B - v|^2),
with u_T, u_B the fluid velocities at y_COM +- d/2 (d from the body volume)
and v the body COM velocity (the code uses the factored form with only the
velocity component along the flow).

Checks
  1 static (six stationary gravels at different heights, see in.drag_lift):
      u_T, u_B (columns 12, 13) equal the table speeds interpolated in
      Python at y_COM +- d/2; the lift (column 11) equals the formula with
      the default C_L = 0.2; the body with its COM below the table has no
      drag but lift > 0; the bodies fully below and fully above the table
      have exactly no lift; the body COM force equals drag + lift
      (fy = drag y + lift); f_water[7] equals the sum of the lift column;
      atom forces are exactly 0
  2 cl 0.5: the lift is the formula with C_L = 0.5, 2.5 times the default
  3 lift no: columns 11-13 are 0, columns 1-10 are the same as in run 1,
      the COM force is the drag only, f_water[7] = 0
  4 moving (four free gravels with different start velocities): on every
      output step the lift equals the formula with the half-step velocity
      used by the force calculation (v_dump - dt/2 fcm/m), |u_rel| (column
      2) agrees with the same velocity; the body at rest has lift > 0 and
      the one faster than the fluid lift < 0; COM force = drag + lift
  5 MPI: runs 1 and 4 on 4 processes give the same rows as serial
  6 warnings: lift yes with uniform flow, cl with lift no; no warning
      for uniform flow without the lift keyword (lift is on by default)
  7 errors: bad cl values, a bad lift value, and buoyancy (on by default)
      without gravity stop LAMMPS with the expected message

Usage
  python validate_lift.py --lmp /path/to/lmp --out /path/to/empty/dir [--mpirun mpirun]
"""
from pathlib import Path
import argparse
import math
import shutil
import subprocess

from validate_drag_force import check, read_dump

HERE = Path(__file__).resolve().parent

# flow table: heights [cm] and fluid speeds [cm/s] (the same as test 9)
Y_TABLE = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
U_TABLE = [0.0, 30.0, 45.0, 62.0, 80.0, 98.0, 115.0]
DIRECTION = (0.6, 0.0, 0.8)    # dir 3 4 (dx dz) in in.drag_lift, normalized

RHO_F = 1.0      # must match in.drag_lift
DT = 1.0e-5      # must match in.drag_lift
CL_DEFAULT = 0.2

TOL_TABLE = 1e-12    # the same linear interpolation, written independently
TOL_LIFT = 1e-9      # vector form vs factored form (cancellation in |u - v|^2)
TOL_SUM = 1e-12      # sums of the same numbers in a different order

# body columns in body.dump (see in.drag_lift)
B_ID, B_MASS, B_X, B_Y, B_Z, B_VX, B_VY, B_VZ, B_FX, B_FY, B_FZ, B_VOL = range(12)


def write_table(path):
    rows = [f'{y!r} {u!r}' for y, u in zip(Y_TABLE, U_TABLE)]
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


def fluid(y):
    return [table_speed(y) * c for c in DIRECTION]


def sq(a):
    return sum(c * c for c in a)


def diameter(volume):
    return (6.0 * volume / math.pi) ** (1.0 / 3.0)


def lift_formula(y, d, v, cl):
    """Wiberg & Smith lift in the original vector form, relative velocities."""
    u_top, u_bot = fluid(y + 0.5 * d), fluid(y - 0.5 * d)
    rel_top = [u_top[k] - v[k] for k in range(3)]
    rel_bot = [u_bot[k] - v[k] for k in range(3)]
    return 0.5 * RHO_F * cl * (0.25 * math.pi * d * d) * (sq(rel_top) - sq(rel_bot))


def check_lift(actual, expected, scale, label):
    """Relative check; the vector form loses digits when F_L << rho A |u - v|^2,
    so the difference is measured against that scale."""
    if not (math.isfinite(actual) and math.isfinite(expected)):
        raise AssertionError(f'{label}: not finite (LAMMPS {actual}, Python {expected})')
    diff = abs(actual - expected) / max(abs(expected), scale, 1e-300)
    if diff > TOL_LIFT:
        raise AssertionError(f'{label}: LAMMPS {actual!r} vs Python {expected!r} '
                             f'(relative difference {diff:.3e} > {TOL_LIFT:g})')
    return diff


def run(command, directory, variables=()):
    """Run in.drag_lift in directory; return (returncode, log text)."""
    shutil.copy(HERE / 'in.drag_lift', directory)
    shutil.copy(HERE / 'data.Gravel_01', directory)
    write_table(directory / 'profile.txt')
    args = [str(c) for c in command] + ['-in', 'in.drag_lift', '-screen', 'none',
                                        '-log', 'log.lammps']
    for name, value in variables:
        args += ['-var', name, value]
    result = subprocess.run(args, cwd=directory, timeout=300,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log = directory / 'log.lammps'
    return result.returncode, result.stdout + (log.read_text() if log.exists() else '')


def run_ok(command, directory, variables=()):
    directory.mkdir()
    code, text = run(command, directory, variables)
    if code != 0:
        raise RuntimeError(f'LAMMPS failed in {directory.name}:\n{text[-3000:]}')
    return text


def read_thermo(directory):
    """log.lammps -> {step: [f_water[1], f_water[2], f_water[3], f_water[7]]}"""
    values, active = {}, False
    for line in (directory / 'log.lammps').read_text().splitlines():
        fields = line.split()
        if fields[:2] == ['Step', 'f_water[1]']:
            active = True
        elif active and fields and fields[0].lstrip('-').isdigit():
            values[int(fields[0])] = list(map(float, fields[1:]))
        elif active:
            active = False
    return values


def frames(directory):
    """{step: ({id: drag row}, {id: body row})} for every step with hydro/drag output"""
    drag, body = read_dump(directory / 'drag.dump'), read_dump(directory / 'body.dump')
    result = {}
    for step, rows in drag.items():
        if not rows:    # step 0: no hydro/drag output yet
            continue
        d = {row[0]: row for row in rows}
        b = {row[B_ID]: row for row in body[step]}
        if sorted(d) != sorted(b):
            raise AssertionError(f'{directory.name} step {step}: body IDs differ')
        result[step] = (d, b)
    return result


def check_force_sum(drag_row, body_row, lift, label):
    """COM force = drag + lift (no contacts, no gravity, no buoyancy)"""
    scale = max(abs(c) for c in drag_row[7:10] + [lift] + body_row[B_FX:B_FZ + 1]) or 1.0
    expected = [drag_row[7], drag_row[8] + lift, drag_row[9]]
    for k in range(3):
        if abs(body_row[B_FX + k] - expected[k]) > TOL_SUM * scale:
            raise AssertionError(f'{label}: COM force component {k + 1} '
                                 f'{body_row[B_FX + k]!r}, expected drag + lift {expected[k]!r}')


def check_global(directory, rows_by_step, label):
    """f_water[7] equals the sum of the lift column"""
    thermo = read_thermo(directory)
    for step, (drag, _) in rows_by_step.items():
        total = sum(row[10] for row in drag.values())
        scale = max([abs(row[10]) for row in drag.values()] + [1e-300])
        if abs(thermo[step][3] - total) > TOL_SUM * scale:
            raise AssertionError(f'{label} step {step}: f_water[7] = {thermo[step][3]!r}, '
                                 f'sum of lift column = {total!r}')


def check_atom_forces(directory, label):
    frames_atoms = read_dump_atoms(directory / 'atoms.dump')
    for step, forces in frames_atoms.items():
        if any(f != 0.0 for row in forces for f in row):
            raise AssertionError(f'{label} step {step}: nonzero atom force')


def read_dump_atoms(path):
    """dump custom (id fx fy fz) -> {step: [[fx, fy, fz], ...]}"""
    lines = path.read_text().splitlines()
    result, cursor = {}, 0
    while cursor < len(lines):
        step, count = int(lines[cursor + 1]), int(lines[cursor + 3])
        result[step] = [list(map(float, row.split()[1:]))
                        for row in lines[cursor + 9:cursor + 9 + count]]
        cursor += 9 + count
    return result


# ---------------------------------------------------------------------- static


def check_static(directory, cl, label):
    """Check 1 (or 2) on every output step; returns the rows of the last step."""
    rows_by_step = frames(directory)
    regions = set()
    for step, (drag, body) in sorted(rows_by_step.items()):
        if len(drag) != 6:
            raise AssertionError(f'{label} step {step}: expected 6 bodies, got {len(drag)}')
        for body_id in sorted(drag):
            row, b = drag[body_id], body[body_id]
            y, d = b[B_Y], diameter(b[B_VOL])
            name = f'{label} step {step} body {body_id:g} (y = {y:.3f})'
            if any(not math.isfinite(c) for c in row):
                raise AssertionError(f'{name}: NaN or inf in the output')
            if b[B_VX:B_VZ + 1] != [0.0, 0.0, 0.0]:
                raise AssertionError(f'{name}: a stationary body moves')
            check(row[11], table_speed(y + 0.5 * d), TOL_TABLE, f'{name}: u_T')
            check(row[12], table_speed(y - 0.5 * d), TOL_TABLE, f'{name}: u_B')

            expected = lift_formula(y, d, [0.0, 0.0, 0.0], cl)
            scale = 0.5 * RHO_F * cl * 0.25 * math.pi * d * d * row[11] ** 2
            check_lift(row[10], expected, scale, f'{name}: lift')
            check_force_sum(row, b, row[10], name)

            top, bot = y + 0.5 * d, y - 0.5 * d
            if top < Y_TABLE[0]:
                region = 'all below'
            elif bot >= Y_TABLE[-1]:
                region = 'all above'
            elif y < Y_TABLE[0]:
                region = 'COM below, top inside'
            elif top >= Y_TABLE[-1]:
                region = 'top above'
            elif any(bot < h <= top for h in Y_TABLE):
                region = 'across a table height'
            else:
                region = 'inside one segment'
            regions.add(region)
            if region in ('all below', 'all above') and row[10] != 0.0:
                raise AssertionError(f'{name}: expected exactly no lift, got {row[10]!r}')
            if region == 'COM below, top inside':
                if row[1] != 0.0 or row[7:10] != [0.0, 0.0, 0.0] or not row[10] > 0.0:
                    raise AssertionError(f'{name}: expected no drag and lift > 0, got {row}')
            if step == max(rows_by_step):
                print(f'  body {body_id:>5g}  y {y:7.3f}  {region:<22}  u_T {row[11]:9.4f}  '
                      f'u_B {row[12]:9.4f}  lift {row[10]:12.6g}')

    wanted = {'inside one segment', 'across a table height', 'top above',
              'COM below, top inside', 'all below', 'all above'}
    if regions != wanted:
        raise AssertionError(f'{label}: bodies cover {regions}, expected {wanted}')
    check_global(directory, rows_by_step, label)
    check_atom_forces(directory, label)
    return rows_by_step[max(rows_by_step)][0]


def check_lift_off(directory, reference, label):
    """Check 3: lift no"""
    rows_by_step = frames(directory)
    drag, body = rows_by_step[max(rows_by_step)]
    for body_id, row in drag.items():
        name = f'{label} body {body_id:g}'
        if row[10:13] != [0.0, 0.0, 0.0]:
            raise AssertionError(f'{name}: lift columns not 0: {row[10:13]}')
        if row[:10] != reference[body_id][:10]:
            raise AssertionError(f'{name}: columns 1-10 differ from the run with lift')
        check_force_sum(row, body[body_id], 0.0, name)
    thermo = read_thermo(directory)
    if any(values[3] != 0.0 for values in thermo.values()):
        raise AssertionError(f'{label}: f_water[7] not 0')


# ---------------------------------------------------------------------- moving


def check_moving(directory, label):
    """Check 4 on every output step; returns the rows of all steps."""
    rows_by_step = frames(directory)
    first = rows_by_step[min(rows_by_step)][1]
    order = sorted(first, key=lambda i: first[i][B_Y])    # bottom to top, see in.drag_lift
    roles = dict(zip(order, ['at rest', 'faster than fluid', 'vertical+lateral', 'against flow']))
    worst, vperp_max, signs = 0.0, 0.0, {}
    for step, (drag, body) in sorted(rows_by_step.items()):
        for body_id in order:
            row, b = drag[body_id], body[body_id]
            y, d = b[B_Y], diameter(b[B_VOL])
            name = f'{label} step {step} body {body_id:g} ({roles[body_id]})'
            if any(not math.isfinite(c) for c in row):
                raise AssertionError(f'{name}: NaN or inf in the output')

            # the force is computed in final_integrate with the half-step
            # velocity, then the velocity gets the second half kick:
            #   v_dump = v_half + dt/2 fcm/m  (cgs: ftm2v = 1)
            v = [b[B_VX + k] - 0.5 * DT * b[B_FX + k] / b[B_MASS] for k in range(3)]
            vpar = sum(v[k] * DIRECTION[k] for k in range(3))
            vperp_max = max(vperp_max, math.sqrt(max(sq(v) - vpar * vpar, 0.0)))

            check(row[11], table_speed(y + 0.5 * d), TOL_TABLE, f'{name}: u_T')
            check(row[12], table_speed(y - 0.5 * d), TOL_TABLE, f'{name}: u_B')
            urel = [fluid(y)[k] - v[k] for k in range(3)]
            worst = max(worst, check(row[1], math.sqrt(sq(urel)), TOL_LIFT, f'{name}: |u_rel|'))

            expected = lift_formula(y, d, v, CL_DEFAULT)
            u_top = fluid(y + 0.5 * d)
            scale = 0.5 * RHO_F * CL_DEFAULT * 0.25 * math.pi * d * d * \
                sq([u_top[k] - v[k] for k in range(3)])
            worst = max(worst, check_lift(row[10], expected, scale, f'{name}: lift'))
            check_force_sum(row, b, row[10], name)
            signs.setdefault(roles[body_id], set()).add(math.copysign(1.0, row[10]))

    if signs['at rest'] != {1.0}:
        raise AssertionError(f'{label}: the body starting at rest should have lift > 0')
    if signs['faster than fluid'] != {-1.0}:
        raise AssertionError(f'{label}: the body faster than the fluid should have lift < 0')
    if vperp_max < 10.0:
        raise AssertionError(f'{label}: no body moves across the flow (|v_perp| {vperp_max})')
    check_global(directory, rows_by_step, label)
    check_atom_forces(directory, label)
    last = rows_by_step[max(rows_by_step)][0]
    for body_id in order:
        print(f'  body {body_id:>5g}  {roles[body_id]:<18}  lift at the last step '
              f'{last[body_id][10]:12.6g}')
    print(f'  {len(rows_by_step)} output steps, largest |v_perp| {vperp_max:.1f} cm/s, '
          f'max relative difference {worst:.2e}')
    return rows_by_step


def compare_runs(rows_a, rows_b, tolerance, label):
    for step, (drag, _) in rows_a.items():
        other = rows_b[step][0]
        for body_id, row in drag.items():
            for k, (a, b) in enumerate(zip(other[body_id], row)):
                if a == b:
                    continue
                scale = max(abs(c) for c in row[7:11]) if 7 <= k <= 10 else abs(b)
                if abs(a - b) > tolerance * max(scale, 1e-300):
                    raise AssertionError(f'{label} step {step} body {body_id:g} column {k + 1}: '
                                         f'{a!r} vs {b!r}')


# ---------------------------------------------------------------------- warnings, errors

UNIFORM = ('flowargs', '50.0 0.0 0.0')
STATIC_SHORT = [('nsteps', '1')]

WARNING_CASES = [
    # (name, variables, text that must appear (None: no warning expected))
    ('uniform_lift_yes', [UNIFORM, ('options', 'buoyancy no lift yes')],
     'lift yes has no effect with uniform flow'),
    ('uniform_default', [UNIFORM, ('options', 'buoyancy no')], None),
    ('cl_with_lift_no', [('options', 'buoyancy no lift no cl 0.3')], 'cl has no effect with lift no'),
]

ERROR_CASES = [
    # (name, options, expected message)
    ('cl_zero', 'buoyancy no cl 0', 'cl must be > 0'),
    ('cl_negative', 'buoyancy no cl -0.1', 'cl must be > 0'),
    ('cl_not_a_number', 'buoyancy no cl abc', 'Expected floating point'),
    ('cl_missing', 'buoyancy no cl', 'Illegal fix hydro/drag cl command'),
    ('lift_not_yes_no', 'buoyancy no lift maybe', 'Expected boolean'),
    ('buoyancy_default_no_gravity', 'lift yes', 'requires the gravity keyword'),
]


def check_warnings(lmp, out):
    for name, variables, text in WARNING_CASES:
        directory = out / f'warning_{name}'
        log = run_ok([lmp], directory, variables + STATIC_SHORT)
        warned = 'WARNING: Fix hydro/drag' in log
        if text is None and warned:
            raise AssertionError(f'warning case {name}: unexpected hydro/drag warning')
        if text is not None and text not in log:
            raise AssertionError(f'warning case {name}: expected warning "{text}" not found')
        if name.startswith('uniform'):
            for step, (drag, _) in frames(directory).items():
                if any(row[10:13] != [0.0, 0.0, 0.0] for row in drag.values()):
                    raise AssertionError(f'warning case {name}: lift in uniform flow')
        print(f'warning case {name:<28} ' +
              (f'warns "{text}"' if text else 'no warning, no lift'))


def check_errors(lmp, out):
    for name, options, message in ERROR_CASES:
        directory = out / f'error_{name}'
        directory.mkdir()
        code, text = run([lmp], directory, [('options', options)] + STATIC_SHORT)
        if code == 0 or message not in text:
            raise AssertionError(f'error case {name}: exit code {code}, '
                                 f'expected message "{message}" not found')
        print(f'error case {name:<28} stops with "{message}"')


# ---------------------------------------------------------------------- main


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
    moving_vars = [('mode', 'moving'), ('nsteps', '100'), ('nout', '10')]

    print('1 static, default C_L = 0.2')
    run_ok([lmp], out / 'static')
    static = check_static(out / 'static', CL_DEFAULT, 'static')

    print('2 static, cl 0.5')
    run_ok([lmp], out / 'static_cl05', [('options', 'buoyancy no cl 0.5')])
    static05 = check_static(out / 'static_cl05', 0.5, 'cl 0.5')
    for body_id, row in static.items():
        if row[10] != 0.0:
            check(static05[body_id][10] / row[10], 2.5, TOL_SUM, f'cl 0.5 / cl 0.2, body {body_id:g}')
    print('  lift with cl 0.5 = 2.5 x lift with the default')

    print('3 static, lift no')
    run_ok([lmp], out / 'static_lift_no', [('options', 'buoyancy no lift no')])
    check_lift_off(out / 'static_lift_no', static, 'lift no')
    print('  no lift, drag columns unchanged, COM force = drag')

    print('4 moving bodies')
    run_ok([lmp], out / 'moving', moving_vars)
    moving = check_moving(out / 'moving', 'moving')

    print('5 MPI, 4 processes')
    run_ok([args.mpirun, '-np', '4', lmp], out / 'static_mpi4')
    compare_runs(frames(out / 'static_mpi4'), frames(out / 'static'), 1e-12, 'static 4 procs')
    run_ok([args.mpirun, '-np', '4', lmp], out / 'moving_mpi4', moving_vars)
    compare_runs(frames(out / 'moving_mpi4'), moving, 1e-10, 'moving 4 procs')
    print('  static and moving: same rows as serial')

    print('6 warnings')
    check_warnings(lmp, out)

    print('7 errors')
    check_errors(lmp, out)

    print('\nAll checks passed.')


if __name__ == '__main__':
    main()
