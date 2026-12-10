/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   Distributed under the GNU General Public License; see LICENSE.
------------------------------------------------------------------------- */

#include "fix_hydro_drag.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "fix_rigid_abrade.h"
#include "force.h"
#include "math_const.h"
#include "math_extra.h"
#include "memory.h"
#include "text_file_reader.h"
#include "tokenizer.h"
#include "update.h"

#include <libqhullcpp/Qhull.h>
#include <libqhullcpp/QhullError.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

using namespace LAMMPS_NS;
using MathConst::MY_PI;

enum { UNIFORM, TABLE };

namespace {
using Point = std::array<double, 2>;

/* ----------------------------------------------------------------------
   2d convex hull of points -> enclosed area and perimeter
   copied from projected_hull_area() in compute_projected_area.cpp and
   changed to also return the perimeter and to sort the points before
   removing duplicates; returns false if the hull cannot be computed
   (fewer than 3 distinct points, all points collinear, Qhull error)
------------------------------------------------------------------------- */

bool hull_area_perimeter(std::vector<Point> &points, double &area, double &perimeter)
{
  // remove exact duplicates, e.g. front and back corners of a cube
  // that is face-on to the flow project onto the same point

  std::sort(points.begin(), points.end());
  points.erase(std::unique(points.begin(), points.end()), points.end());
  if (points.size() < 3) return false;

  // shift and scale the points into a unit box to keep Qhull's
  // tolerances independent of units and position

  Point low = points.front(), high = low;
  for (const auto &p : points)
    for (int k = 0; k < 2; k++) {
      low[k] = std::min(low[k], p[k]);
      high[k] = std::max(high[k], p[k]);
    }
  const double scale = std::max(high[0] - low[0], high[1] - low[1]);
  if (!std::isfinite(scale) || scale <= 0.0) return false;

  std::vector<double> coordinates;
  coordinates.reserve(2 * points.size());
  for (const auto &p : points) {
    coordinates.push_back((p[0] - low[0]) / scale);
    coordinates.push_back((p[1] - low[1]) / scale);
  }

  std::ostringstream diagnostics;
  try {
    orgQhull::Qhull hull;
    hull.setErrorStream(&diagnostics);
    hull.disableOutputStream();
    hull.runQhull("hydro/drag", 2, static_cast<int>(points.size()), coordinates.data(), "Qt");
    // in two dimensions Qhull volume() is the enclosed area and area() is the perimeter
    area = hull.volume() * scale * scale;
    perimeter = hull.area() * scale;
    return std::isfinite(area) && area > 0.0 && std::isfinite(perimeter);
  } catch (const orgQhull::QhullError &) {
    return false;
  }
}

/* ----------------------------------------------------------------------
   two unit vectors e1, e2 spanning the plane perpendicular to the unit
   vector dir; same construction as in compute projected/area: use the
   coordinate axis least parallel to dir as a helper
------------------------------------------------------------------------- */

void plane_basis(const double *dir, double *e1, double *e2)
{
  int axis = 0;
  for (int k = 1; k < 3; k++)
    if (std::abs(dir[k]) < std::abs(dir[axis])) axis = k;
  double helper[3] = {0.0, 0.0, 0.0};
  helper[axis] = 1.0;

  MathExtra::cross3(dir, helper, e1);
  MathExtra::norm3(e1);
  MathExtra::cross3(dir, e1, e2);
}
}    // namespace

/* ----------------------------------------------------------------------
   fix ID group hydro/drag rho <rho> nu <nu> flow <ux> <uy> <uz>
                           [buoyancy yes/no] [lift yes/no] [cl <C_L>]
   or, with a velocity profile read from a file:
   fix ID group hydro/drag rho <rho> nu <nu> flow table <file> dir <dx> <dz>
                           [buoyancy yes/no] [lift yes/no] [cl <C_L>]
   defaults: buoyancy yes, lift yes, cl 0.2
------------------------------------------------------------------------- */

FixHydroDrag::FixHydroDrag(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), rho(0.0), nu(0.0), buoyancy_flag(1), lift_flag(1), cl(0.2),
    flowstyle(UNIFORM), force_flag(0), nmax(0)
{
  flow[0] = flow[1] = flow[2] = 0.0;
  flowdir[0] = flowdir[1] = flowdir[2] = 0.0;
  for (int k = 0; k < 7; k++) ftotal[k] = ftotal_all[k] = 0.0;

  // global vector for thermo: f_ID[1-3] total drag, f_ID[4-6] total buoyancy,
  //   f_ID[7] total lift (y component)
  // local array for dump local: one row per body, 13 columns (see add_body_forces())

  vector_flag = 1;
  size_vector = 7;
  global_freq = 1;
  extvector = 1;

  local_flag = 1;
  size_local_rows = 0;
  size_local_cols = 13;
  local_freq = 1;
  array_local = nullptr;

  // rho, nu and flow are required; remember which ones were given
  // lift and cl are optional; remember whether they were given, for the warnings below

  int rho_set = 0, nu_set = 0, flow_set = 0, lift_set = 0, cl_set = 0;

  int iarg = 3;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "rho") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag rho", error);
      rho = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      rho_set = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg], "nu") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag nu", error);
      nu = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      nu_set = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg], "flow") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag flow", error);
      if (strcmp(arg[iarg + 1], "table") == 0) {
        if (iarg + 6 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag flow table", error);
        if (strcmp(arg[iarg + 3], "dir") != 0)
          error->all(FLERR, "Fix hydro/drag flow table: expected dir after the file name, got {}",
                     arg[iarg + 3]);
        flowstyle = TABLE;
        read_table(arg[iarg + 2]);
        flowdir[0] = utils::numeric(FLERR, arg[iarg + 4], false, lmp);
        flowdir[1] = 0.0;
        flowdir[2] = utils::numeric(FLERR, arg[iarg + 5], false, lmp);
        const double len = MathExtra::len3(flowdir);
        if (len == 0.0) error->all(FLERR, "Fix hydro/drag flow table dir must not be 0 0");
        MathExtra::scale3(1.0 / len, flowdir);
        iarg += 6;
      } else {
        if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag flow", error);
        flowstyle = UNIFORM;
        flow[0] = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        flow[1] = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
        flow[2] = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
        iarg += 4;
      }
      flow_set = 1;
    } else if (strcmp(arg[iarg], "buoyancy") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag buoyancy", error);
      buoyancy_flag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "lift") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag lift", error);
      lift_flag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      lift_set = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg], "cl") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix hydro/drag cl", error);
      cl = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      cl_set = 1;
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown fix hydro/drag keyword: {}", arg[iarg]);
    }
  }

  if (!rho_set) error->all(FLERR, "Fix hydro/drag requires the rho keyword");
  if (!nu_set) error->all(FLERR, "Fix hydro/drag requires the nu keyword");
  if (!flow_set) error->all(FLERR, "Fix hydro/drag requires the flow keyword");
  if (rho <= 0.0) error->all(FLERR, "Fix hydro/drag rho must be > 0");
  if (nu <= 0.0) error->all(FLERR, "Fix hydro/drag nu must be > 0");
  if (!(cl > 0.0)) error->all(FLERR, "Fix hydro/drag cl must be > 0");

  // shear lift needs a velocity gradient, so it is always 0 in uniform flow;
  // warn only if the user asked for lift explicitly (it is on by default)

  if (comm->me == 0) {
    if (!lift_flag && cl_set) error->warning(FLERR, "Fix hydro/drag cl has no effect with lift no");
    if (lift_flag && lift_set && flowstyle == UNIFORM)
      error->warning(FLERR,
                     "Fix hydro/drag lift yes has no effect with uniform flow: "
                     "shear lift needs a velocity profile (flow table)");
  }
}

/* ---------------------------------------------------------------------- */

FixHydroDrag::~FixHydroDrag()
{
  memory->destroy(array_local);
}

/* ----------------------------------------------------------------------
   no mask: this fix is never called by LAMMPS directly, only by
   fix rigid/abrade through add_body_forces()
------------------------------------------------------------------------- */

int FixHydroDrag::setmask()
{
  int mask = 0;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixHydroDrag::init()
{
  // the projected area correction uses the atom radii

  if (!atom->radius_flag) error->all(FLERR, "Fix hydro/drag requires atom attribute radius");
}

/* ----------------------------------------------------------------------
   read the flow table: one line "y u" per height, y = height (simulation
   box y coordinate, y is vertical), u = fluid speed there; '#' starts a comment
   proc 0 reads the file and sends a copy to the other procs
------------------------------------------------------------------------- */

void FixHydroDrag::read_table(const std::string &file)
{
  ytable.clear();
  utable.clear();

  if (comm->me == 0) {
    try {
      TextFileReader reader(file, "fix hydro/drag flow table");
      char *line;
      while ((line = reader.next_line())) {
        ValueTokenizer values(line);
        if (values.count() != 2)
          error->one(FLERR, "Fix hydro/drag flow table {}: expected two numbers (y u), got: {}",
                     file, utils::trim(line));
        ytable.push_back(values.next_double());
        utable.push_back(values.next_double());
      }
    } catch (FileReaderException &e) {
      error->one(FLERR, "Fix hydro/drag cannot read flow table {}: {}", file, e.what());
    } catch (TokenizerException &e) {
      error->one(FLERR, "Fix hydro/drag cannot read flow table {}: {}", file, e.what());
    }

    if (ytable.size() < 2)
      error->one(FLERR, "Fix hydro/drag flow table {} must have at least two lines", file);
    for (std::size_t i = 1; i < ytable.size(); i++)
      if (!(ytable[i] > ytable[i - 1]))
        error->one(FLERR, "Fix hydro/drag flow table {}: heights must be increasing, got {} after {}",
                   file, ytable[i], ytable[i - 1]);
  }

  int n = static_cast<int>(ytable.size());
  MPI_Bcast(&n, 1, MPI_INT, 0, world);
  ytable.resize(n);
  utable.resize(n);
  MPI_Bcast(ytable.data(), n, MPI_DOUBLE, 0, world);
  MPI_Bcast(utable.data(), n, MPI_DOUBLE, 0, world);
}

/* ----------------------------------------------------------------------
   fluid velocity u at position x
   UNIFORM: the same everywhere
   TABLE: speed from table_speed() at height x[1], along flowdir
------------------------------------------------------------------------- */

void FixHydroDrag::fluid_velocity(const double *x, double *u) const
{
  if (flowstyle == UNIFORM) {
    u[0] = flow[0];
    u[1] = flow[1];
    u[2] = flow[2];
    return;
  }

  const double speed = table_speed(x[1]);
  u[0] = speed * flowdir[0];
  u[1] = speed * flowdir[1];
  u[2] = speed * flowdir[2];
}

/* ----------------------------------------------------------------------
   TABLE: fluid speed (along flowdir) at height y, linearly interpolated
     below the first table height the speed is 0,
     above the last table height it is the last table speed
------------------------------------------------------------------------- */

double FixHydroDrag::table_speed(double y) const
{
  // written as !(y >= ...) so that y = NaN gives 0 and never indexes the table

  if (!(y >= ytable.front())) return 0.0;
  if (y >= ytable.back()) return utable.back();

  // i = first table height above y, so ytable[i-1] <= y < ytable[i]
  const auto i = std::upper_bound(ytable.begin(), ytable.end(), y) - ytable.begin();
  const double w = (y - ytable[i - 1]) / (ytable[i] - ytable[i - 1]);
  return utable[i - 1] + w * (utable[i] - utable[i - 1]);
}

/* ----------------------------------------------------------------------
   add drag, buoyancy and shear lift to the COM force of each body
------------------------------------------------------------------------- */

void FixHydroDrag::add_body_forces(FixRigidAbrade *rigid)
{
  // buoyancy uses the gravity vector that fix rigid/abrade gets from its
  // gravity keyword; without that keyword rigid->gvec is not set
  // buoyancy is on by default, so say how to turn it off

  if (buoyancy_flag && !rigid->id_gravity)
    error->all(FLERR,
               "Fix hydro/drag buoyancy (on by default) requires the gravity keyword of "
               "fix rigid/abrade; add gravity to fix rigid/abrade, or use buoyancy no");

  const int nbody = rigid->nlocal_body;
  bodydata.resize(nbody);

  // reset output: totals for the global vector, one local row per body

  for (int k = 0; k < 7; k++) ftotal[k] = 0.0;
  force_flag = 0;
  if (nbody > nmax) {
    memory->destroy(array_local);
    nmax = nbody;
    memory->create(array_local, nmax, size_local_cols, "hydro/drag:array_local");
  }
  size_local_rows = nbody;

  // 1. per body: relative velocity, and the plane (e1, e2) perpendicular
  //    to the flow, in body coordinates
  //    the vertices (displace) are stored in body coordinates, so it is
  //    cheaper to rotate the one flow direction than all the vertices

  for (int ibody = 0; ibody < nbody; ibody++) {
    FixRigidAbrade::Body &b = rigid->body[ibody];
    BodyData &bd = bodydata[ibody];
    bd.points.clear();
    bd.rmax = 0.0;

    // fluid velocity at the body COM

    double uf[3];
    fluid_velocity(b.xcm, uf);
    bd.urel[0] = uf[0] - b.vcm[0];
    bd.urel[1] = uf[1] - b.vcm[1];
    bd.urel[2] = uf[2] - b.vcm[2];
    bd.umag = MathExtra::len3(bd.urel);

    // no relative flow: no drag, and no flow direction to project along

    if (bd.umag == 0.0) continue;

    double uhat[3], dir[3];
    uhat[0] = bd.urel[0] / bd.umag;
    uhat[1] = bd.urel[1] / bd.umag;
    uhat[2] = bd.urel[2] / bd.umag;
    MathExtra::transpose_matvec(b.ex_space, b.ey_space, b.ez_space, uhat, dir);
    plane_basis(dir, bd.e1, bd.e2);
  }

  // 2. one pass over the atoms: project the surface atoms of each body

  collect_projected_points(rigid);

  // 3. per body: buoyancy, then shape factors, projected area and drag force

  for (int ibody = 0; ibody < nbody; ibody++) {
    FixRigidAbrade::Body &b = rigid->body[ibody];
    BodyData &bd = bodydata[ibody];

    // buoyancy -rho_f V g, does not depend on the flow, so it is added
    // before the no-flow skip below
    // gvec is an acceleration (force/mass units), so no ftm2v, the same as
    // fix rigid/abrade adding gravity as gvec * mass
    // assumes the body is fully submerged and of uniform density: the
    // centre of buoyancy is the COM, so there is no torque

    if (buoyancy_flag) {
      const double mfluid = rho * b.volume;    // mass of displaced fluid
      for (int k = 0; k < 3; k++) {
        b.fcm[k] -= mfluid * rigid->gvec[k];
        ftotal[3 + k] -= mfluid * rigid->gvec[k];
      }
    }

    // shape factors from the body volume and surface area,
    // both kept up to date by fix rigid/abrade after abrasion
    // d = diameter of the sphere with the same volume
    // phi = sphericity
    // a closed, outward-oriented mesh always has volume > 0 and phi < 1
    //   (isoperimetric inequality: a sphere has the smallest surface area
    //   for its volume; round-off is far too small to change that)
    // anything else means a broken mesh and would make the drag formula
    //   inf or NaN (phi > 1: pow of a negative number; V <= 0: d <= 0),
    //   so stop with an error instead of clamping
    // the tests are written as !(x > 0) so that NaN values fail them too

    const double d = cbrt(6.0 * b.volume / MY_PI);
    const double phi = MY_PI * d * d / b.surface_area;
    if (!(b.volume > 0.0) || !(b.surface_area > 0.0) || !(phi <= 1.0))
      error->one(FLERR,
                 "Fix hydro/drag: rigid body {} has an invalid surface mesh "
                 "(volume {}, surface area {}, sphericity {}); volume and surface area "
                 "must be > 0 and sphericity <= 1, so the mesh may be open, "
                 "inward-oriented or self-intersecting",
                 atom->tag[b.ilocal], b.volume, b.surface_area, phi);

    // local output row for this body:
    //   1 body ID (atom ID of its COM atom), 2 |u_rel|, 3 Re, 4 C_D,
    //   5 phi, 6 phi_perp, 7 A_perp, 8-10 drag force,
    //   11 lift force (y), 12 u_T, 13 u_B (fluid speeds at the top and bottom)
    // without relative flow at the COM, columns 3, 4, 6-10 are 0
    // without lift (lift no, or uniform flow), columns 11-13 are 0

    double *row = array_local[ibody];
    for (int k = 0; k < size_local_cols; k++) row[k] = 0.0;
    row[0] = static_cast<double>(atom->tag[b.ilocal]);
    row[1] = bd.umag;
    row[4] = phi;

    // shear lift, Wiberg & Smith (1985), eq. (11):
    //   F_L = 1/2 rho C_L A (|u_T - v|^2 - |u_B - v|^2)
    // u_T, u_B = fluid velocity at the top and bottom of the body, v = body
    // COM velocity (relative velocity, as in Wiberg & Smith)
    // the body is treated as its volume-equivalent sphere: top and bottom at
    //   y_c +- d/2, A = pi d^2/4 (Wiberg & Smith: alpha_L = A D/V = 1.5)
    // the table velocities are all along flowdir, so with v_par = v . flowdir
    // the parts of v normal to the flow cancel:
    //   |u_T - v|^2 - |u_B - v|^2 = (u_T - u_B) (u_T + u_B - 2 v_par)
    // so lift is > 0 (up) for a body slower than the mean of u_T and u_B,
    //   and < 0 (down) for a faster one
    // direction fixed to +y (the profile gradient direction, as Krecic &
    //   Hanes 1996 do with this formula; Wiberg & Smith only say "normal to
    //   the flow"); added to the COM force only, no torque, no abrasion
    // uniform flow has no velocity gradient, so no lift
    // computed before the no-flow skip below: zero relative flow at the COM
    //   does not mean zero lift, e.g. a body with its COM below the table
    //   (fluid speed 0 there) and its top inside the table
    // divide by ftm2v to convert mass*length/time^2 to force units, as for drag

    if (lift_flag && flowstyle == TABLE) {
      const double utop = table_speed(b.xcm[1] + 0.5 * d);
      const double ubot = table_speed(b.xcm[1] - 0.5 * d);
      const double vpar = MathExtra::dot3(b.vcm, flowdir);
      const double flift = 0.5 * rho * cl * (0.25 * MY_PI * d * d) * (utop - ubot) *
          (utop + ubot - 2.0 * vpar) / force->ftm2v;
      b.fcm[1] += flift;
      ftotal[6] += flift;
      row[10] = flift;
      row[11] = utop;
      row[12] = ubot;
    }

    // no relative flow: no drag (no flow direction to project along)

    if (bd.umag == 0.0) continue;

    // every atom of the body except its COM atom must have been collected,
    // from this process or sent by others; a missing atom would silently
    // shrink the projected area, so stop instead

    if (static_cast<bigint>(bd.points.size()) + 1 != b.natoms)
      error->one(FLERR,
                 "Fix hydro/drag collected {} surface atoms of rigid body {} on proc {} "
                 "at step {}, but the body has {} atoms (including its COM atom)",
                 bd.points.size(), atom->tag[b.ilocal], comm->me, update->ntimestep, b.natoms);

    // projected area: 2d convex hull of the projected atom centres

    double area, perimeter;
    if (!hull_area_perimeter(bd.points, area, perimeter))
      error->one(FLERR, "Fix hydro/drag cannot compute the projected area of rigid body {}",
                 atom->tag[b.ilocal]);

    // atom radius correction: the hull of the atom centres grown outwards
    // by the atom radius r has the exact area A + P*r + pi*r^2
    // (A = hull area, P = hull perimeter; assumes one radius per body)
    // this assumes the offset keyword of fix rigid/abrade: d and phi come
    //   from the body volume and surface area, i.e. the template mesh, and
    //   offset moves the atom centres inwards by r, so growing their hull
    //   by r gives back the outline of that same mesh
    //   without offset the atom centres sit on the mesh and A_perp is too
    //   large (about 1/3 for the example sphere); fix rigid/abrade warns

    const double r = bd.rmax;
    const double aperp = area + perimeter * r + MY_PI * r * r;

    // transverse sphericity

    const double phiperp = 0.25 * MY_PI * d * d / aperp;

    // drag force, Holzer & Sommerfeld (2008), simplified form with
    // phi_parallel replaced by phi_perp:
    //   F = 1/2 rho (pi d^2/4) C_D |u| urel
    // with Re = |u| d / nu substituted and multiplied out,
    //   C_D |u| = a1 + a2 sqrt|u| + a3 |u|
    // so nothing is divided by |u| or Re (no 0*inf = NaN as |u| -> 0)
    // divide by ftm2v to convert mass*length/time^2 to force units

    const double nud = nu / d;
    const double a1 = (8.0 / sqrt(phiperp) + 16.0 / sqrt(phi)) * nud;
    const double a2 = 3.0 / pow(phi, 0.75) * sqrt(nud);
    const double a3 = 0.42 * pow(10.0, 0.4 * pow(-log10(phi), 0.2)) / phiperp;

    const double coeff = 0.5 * rho * (0.25 * MY_PI * d * d) *
        (a1 + a2 * sqrt(bd.umag) + a3 * bd.umag) / force->ftm2v;

    // add to the COM force only, not to the atoms, so drag never drives
    // abrasion; no torque

    for (int k = 0; k < 3; k++) {
      const double fdrag = coeff * bd.urel[k];
      b.fcm[k] += fdrag;
      ftotal[k] += fdrag;
      row[7 + k] = fdrag;
    }

    // diagnostics only, not used for the force: Re and C_D
    // (here |u| > 0, so dividing by it is safe)

    row[2] = bd.umag * d / nu;
    row[3] = (a1 + a2 * sqrt(bd.umag) + a3 * bd.umag) / bd.umag;
    row[5] = phiperp;
    row[6] = aperp;
  }
}

/* ----------------------------------------------------------------------
   global vector: 1-3 total drag force, 4-6 total buoyancy force,
   7 total lift force (y component),
   summed over all bodies, from the last call of add_body_forces()
------------------------------------------------------------------------- */

double FixHydroDrag::compute_vector(int n)
{
  if (force_flag == 0) {
    MPI_Allreduce(ftotal, ftotal_all, 7, MPI_DOUBLE, MPI_SUM, world);
    force_flag = 1;
  }
  return ftotal_all[n];
}

/* ----------------------------------------------------------------------
   bucket method: each surface atom of a body with relative flow is
   projected onto that body's plane (e1, e2) and appended to that body's
   point list, and the largest atom radius of each body is recorded
   uses the atom centres in body coordinates (displace), so periodic
   images do not matter; the COM atom of each body is skipped
   only local atoms are used (their displace is always up to date, and
   each atom is local on exactly one process, so no atom is counted twice)
   MPI: a body owned by this process can have surface atoms that are local
   on other processes, and ghost atoms do not cover the whole body (e.g.
   comm_modify mode multi ghosts the surface atoms only within the
   neighbor cutoff); so each process sends the local atoms of bodies it
   does not own to the owning process (Body::owner_proc of the ghost copy
   of the body), as {body ID, displace (3), radius}; the owner projects
   them with its own (e1, e2)
   on one process nothing is sent and only the first pass is done
------------------------------------------------------------------------- */

namespace {
constexpr int RECORD = 5;    // doubles per sent atom: body ID, displace (3), radius
}

void FixHydroDrag::collect_projected_points(FixRigidAbrade *rigid)
{
  const int nlocal = atom->nlocal;
  const int nbody = static_cast<int>(bodydata.size());
  const int nall_body = rigid->nlocal_body + rigid->nghost_body;
  const int nprocs = comm->nprocs;
  const int me = comm->me;
  tagint *tag = atom->tag;
  double *radius = atom->radius;

  // project one atom (displace x, radius r) onto the plane of owned body ibody

  auto add_point = [this](int ibody, const double *x, double r) {
    BodyData &bd = bodydata[ibody];
    if (bd.umag == 0.0) return;
    bd.points.push_back({MathExtra::dot3(x, bd.e1), MathExtra::dot3(x, bd.e2)});
    bd.rmax = std::max(bd.rmax, r);
  };

  // owning process of the ghost body ibody, with sanity checks

  auto owner_of = [&](int i, int ibody) {
    if (ibody >= nall_body)
      error->one(FLERR, "Fix hydro/drag: atom {} has an invalid rigid body index {}", tag[i],
                 ibody);
    const int owner = rigid->body[ibody].owner_proc;
    if (owner < 0 || owner >= nprocs || owner == me)
      error->one(FLERR,
                 "Fix hydro/drag: atom {} on proc {} is in rigid body {} with an invalid "
                 "owning process {}",
                 tag[i], me, rigid->bodytag[i], owner);
    return owner;
  };

  // 1. pass over the local atoms: project the atoms of owned bodies,
  //    count the atoms of other bodies per owning process

  sendcounts.assign(nprocs, 0);

  for (int i = 0; i < nlocal; i++) {
    const int ibody = rigid->atom2body[i];
    if (ibody < 0) continue;                        // not in a rigid body
    if (rigid->bodytag[i] == tag[i]) continue;      // COM atom of the body

    if (ibody < nbody) {
      add_point(ibody, rigid->displace[i], radius[i]);
    } else {
      sendcounts[owner_of(i, ibody)] += RECORD;
    }
  }

  // on one process every body is owned here (a local atom never points to
  // a ghost body: atom->map() prefers the local COM atom, and owner_of()
  // would have stopped if one did), so there is nothing to exchange

  if (nprocs == 1) return;

  // 2. exchange the counts, then the atoms

  recvcounts.resize(nprocs);
  MPI_Alltoall(sendcounts.data(), 1, MPI_INT, recvcounts.data(), 1, MPI_INT, world);

  senddispls.resize(nprocs);
  recvdispls.resize(nprocs);
  int nsend = 0, nrecv = 0;
  for (int p = 0; p < nprocs; p++) {
    senddispls[p] = nsend;
    recvdispls[p] = nrecv;
    nsend += sendcounts[p];
    nrecv += recvcounts[p];
  }

  // at least one element, so that data() is never a null pointer

  sendbuf.resize(std::max(nsend, 1));
  recvbuf.resize(std::max(nrecv, 1));

  // second pass over the local atoms: pack the atoms counted above, in the
  // same order, at the next free slot of their owning process

  sendnext = senddispls;
  for (int i = 0; i < nlocal; i++) {
    const int ibody = rigid->atom2body[i];
    if (ibody < nbody) continue;                    // not in a body, or owned here
    if (rigid->bodytag[i] == tag[i]) continue;      // same filters as the first pass

    const int owner = owner_of(i, ibody);
    double *buf = &sendbuf[sendnext[owner]];
    buf[0] = ubuf(rigid->bodytag[i]).d;
    buf[1] = rigid->displace[i][0];
    buf[2] = rigid->displace[i][1];
    buf[3] = rigid->displace[i][2];
    buf[4] = radius[i];
    sendnext[owner] += RECORD;
  }

  // every slot must have been filled exactly

  for (int p = 0; p < nprocs; p++)
    if (sendnext[p] != senddispls[p] + sendcounts[p])
      error->one(FLERR, "Fix hydro/drag: inconsistent send buffer for proc {} on proc {}", p, me);

  MPI_Alltoallv(sendbuf.data(), sendcounts.data(), senddispls.data(), MPI_DOUBLE, recvbuf.data(),
                recvcounts.data(), recvdispls.data(), MPI_DOUBLE, world);

  // 3. project the received atoms onto the plane of their body, which must
  //    be owned here: its COM atom must be a local atom of this process

  for (int m = 0; m < nrecv; m += RECORD) {
    const tagint bodyid = static_cast<tagint>(ubuf(recvbuf[m]).i);
    const int iowner = atom->map(bodyid);
    if (iowner < 0 || iowner >= nlocal)
      error->one(FLERR,
                 "Fix hydro/drag: proc {} received an atom of rigid body {}, but the COM atom "
                 "of that body is not owned by this process",
                 me, bodyid);
    const int ibody = rigid->bodyown[iowner];
    if (ibody < 0 || ibody >= nbody)
      error->one(FLERR,
                 "Fix hydro/drag: proc {} received an atom of rigid body {}, but that body is "
                 "not owned by this process",
                 me, bodyid);
    add_point(ibody, &recvbuf[m + 1], recvbuf[m + 4]);
  }
}
