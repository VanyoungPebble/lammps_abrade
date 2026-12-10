"""Validation tests 4-6 for fix hydro/drag: a free body moved by the fluid.

Test 4  no gravity, the body starts at rest and is carried by a uniform flow
        (sphere along x, 2 x 3 x 4 box along (1, 2, 3)): v(t) agrees with an
        independent ODE solution (scipy solve_ivp, Holzer C_D in its Re form)
Test 5  still water, gravity and buoyancy, the body starts at rest and settles
        (sphere, box): v(t) agrees with the ODE solution, the final velocity
        with the terminal velocity from (m - rho_f V) g = drag(v_t), and the
        buoyancy output with -rho_f V g
Test 6  on every run above and on a fast oblique flow (1000 cm/s): the drag
        never reaches the atoms, so the atom forces stay exactly 0, the body
        volume and surface area never change, the wear energy and the abraded
        volume stay 0; also no torque, so the body does not start to turn
        (the abraded volume check needs rigid/abrade 25265a1 or later)

Tests 4 and 5 run every case with dt and 2*dt. The scheme is explicit (drag
from the half-step velocity, and the first half step of a run has no drag or
gravity), so the difference from the ODE should shrink about in proportion
to dt; the ratio of the two errors is printed.

Usage
  python validate_motion.py --lmp /path/to/lmp --out /path/to/empty/dir
"""
from pathlib import Path
import argparse
import math
import shutil
import subprocess

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent

# must match in.drag_motion
RHO_F = 1.0      # fluid density [g/cm^3]
NU_F = 0.01      # kinematic viscosity [cm^2/s]
GRAVITY = 981.0  # [cm/s^2] along -z when gravity is on

DATA = {
    'Sphere': HERE / 'data.Sphere',
    'Box': HERE.parent / 'Projected_Area' / 'data.Box',
}

OBLIQUE = np.array([1.0, 2.0, 3.0]) / math.sqrt(14.0)
DT = 1e-5

# name: test, shape, flow [cm/s], gravity, duration [s], output interval [s]
CASES = {
    't4_sphere': (4, 'Sphere', 50.0 * np.array([1.0, 0.0, 0.0]), False, 0.5, 0.01),
    't4_box': (4, 'Box', 50.0 * OBLIQUE, False, 0.5, 0.01),
    't5_sphere': (5, 'Sphere', np.zeros(3), True, 1.0, 0.02),
    't5_box': (5, 'Box', np.zeros(3), True, 1.0, 0.02),
    't6_box_fast': (6, 'Box', 1000.0 * OBLIQUE, False, 0.05, 0.005),
}

TOL_ODE = 1e-3         # max |v_LAMMPS - v_ODE| / velocity scale, with dt = 1e-5
TOL_TERMINAL = 1e-3    # final velocity vs terminal velocity
TOL_EXACT = 1e-12      # buoyancy output


# ---------------------------------------------------------------- reading

def read_dump(path):
    """dump file -> {step: array of rows}"""
    lines = path.read_text().splitlines()
    frames, cursor = {}, 0
    while cursor < len(lines):
        step, count = int(lines[cursor + 1]), int(lines[cursor + 3])
        rows = [list(map(float, row.split())) for row in lines[cursor + 9:cursor + 9 + count]]
        frames[step] = np.array(rows)
        cursor += 9 + count
    return frames


def read_total(path):
    """fix ave/time file -> {step: array of values}"""
    values = {}
    for line in path.read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        fields = line.split()
        values[int(fields[0])] = np.array(list(map(float, fields[1:])))
    return values


# ------------------------------------------------- independent reference

def holzer_cd(re, phi, phi_perp):
    """Holzer & Sommerfeld (2008) C_D in its original form, with phi_parallel
    replaced by phi_perp (as in fix hydro/drag)."""
    return (8.0 / re / math.sqrt(phi_perp) + 16.0 / re / math.sqrt(phi)
            + 3.0 / math.sqrt(re) / phi ** 0.75
            + 0.42 * 10.0 ** (0.4 * (-math.log10(phi)) ** 0.2) / phi_perp)


class Body:
    """shape quantities of a body, from the LAMMPS output"""

    def __init__(self, mass, volume, area, aperp):
        self.mass, self.volume = mass, volume
        self.d = (6.0 * volume / math.pi) ** (1.0 / 3.0)
        self.aref = 0.25 * math.pi * self.d ** 2
        self.phi = math.pi * self.d ** 2 / area
        self.phi_perp = self.aref / aperp

    def drag(self, w):
        """drag force for relative velocity w = u_fluid - v_body"""
        wmag = float(np.linalg.norm(w))
        if wmag == 0.0:
            return np.zeros(3)
        cd = holzer_cd(wmag * self.d / NU_F, self.phi, self.phi_perp)
        return 0.5 * RHO_F * self.aref * cd * wmag * w


def solve_ode(body, flow, gravity, times):
    """v(t) from m dv/dt = drag(u - v) + (m - rho_f V) g, v(0) = 0"""
    g = np.array([0.0, 0.0, -GRAVITY]) if gravity else np.zeros(3)
    weight = (body.mass - RHO_F * body.volume) * g    # gravity + buoyancy

    def rhs(_, v):
        return (body.drag(flow - v) + weight) / body.mass

    scale = max(float(np.linalg.norm(flow)), 1.0)
    solution = solve_ivp(rhs, (0.0, times[-1]), np.zeros(3), method='DOP853', t_eval=times,
                         rtol=1e-12, atol=1e-12 * scale)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.y.T


def terminal_velocity(body):
    """settling speed where the drag balances gravity minus buoyancy"""
    weight = (body.mass - RHO_F * body.volume) * GRAVITY

    def balance(v):
        return float(np.linalg.norm(body.drag(np.array([0.0, 0.0, v])))) - weight

    return brentq(balance, 1e-6, 1e5, xtol=1e-14, rtol=1e-14)


# ------------------------------------------------------------ one run

def run_lammps(lmp, out, name, shape, flow, gravity, dt, duration, interval):
    directory = out / name
    directory.mkdir(parents=True)
    shutil.copy(HERE / 'in.drag_motion', directory)
    shutil.copy(DATA[shape], directory / f'data.{shape}')

    variables = dict(shape=shape, ux=repr(float(flow[0])), uy=repr(float(flow[1])),
                     uz=repr(float(flow[2])), gravity=int(gravity),
                     buoyancy='yes' if gravity else 'no', dt=repr(dt),
                     nsteps=round(duration / dt), nevery=round(interval / dt))
    command = [str(lmp), '-in', 'in.drag_motion', '-screen', 'none', '-log', 'log.lammps']
    for key, value in variables.items():
        command += ['-var', key, str(value)]
    result = subprocess.run(command, cwd=directory, timeout=600,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0:
        log = directory / 'log.lammps'
        tail = log.read_text().splitlines()[-20:] if log.exists() else []
        raise RuntimeError(f'LAMMPS failed for {name}:\n{result.stdout}\n' + '\n'.join(tail))
    return directory


def check_run(directory, name, flow, gravity, dt):
    """test 6 checks and the data for tests 4 and 5; returns (times, v, body)"""
    body_frames = read_dump(directory / 'body.dump')
    drag_frames = read_dump(directory / 'drag.dump')
    atom_frames = read_dump(directory / 'atoms.dump')
    total = read_total(directory / 'total.txt')
    steps = sorted(body_frames)

    # body columns: 0 id, 1 mass, 2-4 v, 5-7 omega, 8 volume, 9 surface area,
    #               10 wear energy, 11 abraded volume
    rows = np.array([body_frames[s][0] for s in steps])
    if not np.all(np.isfinite(rows)):
        raise AssertionError(f'{name}: NaN or inf in the body output')

    # test 6: no per-atom force, no shape change, no wear, no torque
    for s in steps:
        if np.any(atom_frames[s][:, 1:4] != 0.0):
            raise AssertionError(f'{name}: non-zero atom force at step {s}')
    if np.any(rows[:, 8] != rows[0, 8]) or np.any(rows[:, 9] != rows[0, 9]):
        raise AssertionError(f'{name}: body volume or surface area changed')
    if np.any(rows[:, 10] != 0.0):
        raise AssertionError(f'{name}: wear energy is not 0')
    if np.any(rows[:, 11] != 0.0):
        raise AssertionError(f'{name}: abraded volume is not 0')
    if np.any(rows[:, 5:8] != 0.0):
        raise AssertionError(f'{name}: the body started to turn')

    # hydro/drag rows (none at step 0): A_perp must stay the same, since the
    # body does not turn and the flow direction relative to it is fixed
    # (up to round-off in the direction of u - v, about 1e-14 relative)
    drag_rows = np.array([drag_frames[s][0] for s in steps if len(drag_frames[s])])
    if not np.all(np.isfinite(drag_rows)):
        raise AssertionError(f'{name}: NaN or inf in the hydro/drag output')
    aperp = drag_rows[drag_rows[:, 1] > 0.0, 6]
    if np.max(np.abs(aperp - aperp[0])) > TOL_EXACT * aperp[0]:
        raise AssertionError(f'{name}: A_perp changed')

    body = Body(mass=rows[0, 1], volume=rows[0, 8], area=rows[0, 9], aperp=aperp[0])

    # buoyancy output: -rho_f V g (only with gravity), otherwise 0
    expected = np.array([0.0, 0.0, RHO_F * body.volume * GRAVITY]) if gravity else np.zeros(3)
    for s in steps[1:]:
        buoyancy = total[s][3:6]
        if buoyancy[0] != 0.0 or buoyancy[1] != 0.0 or (
                abs(buoyancy[2] - expected[2]) > TOL_EXACT * max(expected[2], 1.0)):
            raise AssertionError(f'{name}: buoyancy {buoyancy} vs {expected}')

    times = np.array(steps) * dt
    return times, rows[:, 2:5], body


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

    print(f'{"case":<22}{"dt":>8}{"phi_perp":>10}{"v_final":>12}{"v_ref":>12}'
          f'{"ODE error":>12}{"ratio":>8}')
    for name, (test, shape, flow, gravity, duration, interval) in CASES.items():
        errors = {}
        dts = (DT, 2 * DT) if test in (4, 5) else (DT,)
        for dt in dts:
            run = f'{name}_dt{dt:g}'
            directory = run_lammps(lmp, out, run, shape, flow, gravity, dt, duration, interval)
            times, v, body = check_run(directory, run, flow, gravity, dt)
            if test == 6:
                print(f'{run:<22}{dt:>8g}{body.phi_perp:>10.4f}'
                      f'{float(np.linalg.norm(v[-1])):>12.5f}{"":>12}{"":>12}{"":>8}')
                continue

            # tests 4 and 5: compare v(t) with the ODE solution
            v_ode = solve_ode(body, flow, gravity, times)
            scale = float(np.linalg.norm(flow)) if test == 4 else terminal_velocity(body)
            errors[dt] = float(np.max(np.linalg.norm(v - v_ode, axis=1))) / scale
            v_ref = float(np.linalg.norm(v_ode[-1]))

            if test == 5:
                # final velocity: straight down at the terminal velocity
                v_ref = scale
                if v[-1][0] != 0.0 or v[-1][1] != 0.0:
                    raise AssertionError(f'{run}: settling velocity not vertical {v[-1]}')
                if abs(-v[-1][2] - scale) > TOL_TERMINAL * scale:
                    raise AssertionError(f'{run}: final velocity {v[-1][2]} vs terminal {-scale}')

            ratio = f'{errors[2 * DT] / errors[DT]:.2f}' if len(errors) == 2 else ''
            print(f'{run:<22}{dt:>8g}{body.phi_perp:>10.4f}'
                  f'{float(np.linalg.norm(v[-1])):>12.5f}{v_ref:>12.5f}'
                  f'{errors[dt]:>12.2e}{ratio:>8}')

        if test in (4, 5) and errors[DT] > TOL_ODE:
            raise AssertionError(f'{name}: ODE error {errors[DT]:.3e} > {TOL_ODE:g} with dt = {DT:g}')

    print('\nAll checks passed.')


if __name__ == '__main__':
    main()
