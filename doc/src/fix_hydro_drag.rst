.. index:: fix hydro/drag

fix hydro/drag command
======================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID hydro/drag rho rho_f nu nu_f flow flowargs keyword value

* ID, group-ID are documented in :doc:`fix <fix>` command (the group is not used)
* hydro/drag = style name of this fix command
* rho rho_f = fluid mass density (mass/volume units)
* nu nu_f = fluid kinematic viscosity (length^2/time units)
* flow flowargs = steady fluid velocity, one of

  .. parsed-literal::

       *ux uy uz* = uniform fluid velocity (velocity units)
       *table file dir dx dz* = vertical velocity profile u(y) read from a file
         file = name of the table file (see below)
         dx dz = flow direction in the horizontal xz plane (need not be normalized)

* zero or more keyword/value pairs may be appended

  .. parsed-literal::

       *buoyancy* value = *yes* or *no*
         yes = also add the buoyancy force of the fully submerged body
         no = no buoyancy
       *lift* value = *yes* or *no*
         yes = also add the shear lift force (needs *flow table*)
         no = no lift
       *cl* value = C_L
         C_L = shear lift coefficient (> 0)

Examples
""""""""

.. code-block:: LAMMPS

   fix grav none gravity 981.0 vector 0 -1 0
   fix water all hydro/drag rho 1.0 nu 0.01 flow table profile.txt dir 1 0
   fix abrade all rigid/abrade ${H} 0.25 ${density} molecule normals offset gravity grav drag water

   fix water all hydro/drag rho 1.0 nu 0.01 flow table profile.txt dir 1 0 cl 0.3

   fix water all hydro/drag rho 1.0 nu 0.01 flow 50.0 0.0 0.0 buoyancy no
   fix abrade all rigid/abrade ${H} 0.25 ${density} molecule normals offset drag water

Description
"""""""""""

Add a hydrodynamic drag force, a buoyancy force and a shear lift force to
each body of a :doc:`fix rigid/abrade <fix_rigid_abrade>` command.  This fix
only holds the fluid parameters and computes the forces.  It does not act
on its own: the *drag* keyword of fix rigid/abrade must name this fix.
Fix rigid/abrade then calls it every timestep, after it has summed the
atom forces and added Langevin and gravity forces, and the forces are added
to the center-of-mass force of each body.  They are never added to the
per-atom forces, so they do not drive abrasion.  No torque is applied.

The drag follows the correlation of Holzer and Sommerfeld
:ref:`(Holzer) <Holzer>` in its simplified form, with the lengthwise
sphericity replaced by the crosswise sphericity:

.. math::

   C_D = \frac{8}{Re\sqrt{\Phi_\perp}} + \frac{16}{Re\sqrt{\Phi}}
       + \frac{3}{\sqrt{Re}\,\Phi^{3/4}}
       + \frac{0.42 \cdot 10^{0.4(-\log_{10}\Phi)^{0.2}}}{\Phi_\perp}

with :math:`Re = |u| d/\nu`, the relative velocity
:math:`\mathbf{u} = \mathbf{u}_f - \mathbf{v}_{cm}` of the fluid with respect
to the body center of mass (the fluid velocity
:math:`\mathbf{u}_f` is taken at the center of mass, see below), the volume-equivalent sphere diameter
:math:`d = (6V/\pi)^{1/3}`, the sphericity :math:`\Phi = \pi d^2/S` and the
crosswise sphericity :math:`\Phi_\perp = (\pi d^2/4)/A_\perp`.  The volume
*V* and surface area *S* are those computed by fix rigid/abrade, and are
updated when a body abrades.  A closed surface mesh with outward normals
always has :math:`V > 0` and :math:`\Phi < 1`; if a body has
:math:`V \le 0`, :math:`S \le 0` or :math:`\Phi > 1` (an open,
inward-oriented or self-intersecting mesh), this fix stops with an error
instead of computing an invalid force.  The force

.. math::

   \mathbf{F}_D = \tfrac{1}{2}\rho_f \frac{\pi d^2}{4} C_D |u|\, \mathbf{u}
               = \tfrac{1}{2}\rho_f \frac{\pi d^2}{4}
                 \left[a_1 + a_2\sqrt{|u|} + a_3|u|\right] \mathbf{u}

is evaluated in the second form, where *Re* has been multiplied out, so
nothing is divided by :math:`|u|` and the force goes to zero smoothly as the
body approaches the fluid velocity.  A body with no relative velocity gets
no drag.

The projected area :math:`A_\perp` normal to the relative velocity is
computed every timestep.  The surface atom centers of the body (excluding
its center-of-mass atom), in body coordinates, are projected onto the plane
normal to the relative velocity, and the Qhull library computes the area *A*
and perimeter *P* of their two-dimensional convex hull.  The atom radius
*r* is then included exactly for the hull grown outwards by *r*:
:math:`A_\perp = A + P r + \pi r^2`, with *r* the largest radius of the
body's surface atoms.  This correction assumes that fix rigid/abrade uses
its *offset* keyword: :math:`d` and :math:`\Phi` come from the body volume
and surface area, which are computed from the triangulated surface, and
*offset* moves the surface atoms inwards by their radius, so the grown hull
matches the outline of that same surface.  Without *offset* the atom
centers lie on the surface, :math:`A_\perp` is too large and
:math:`\Phi_\perp` too small (for a sphere of 387 atoms, :math:`\Phi_\perp`
= 0.75 instead of 0.99), and fix rigid/abrade prints a warning.  For a
non-convex body the convex hull overestimates the silhouette.

With *flow ux uy uz* the fluid velocity is the same everywhere.  With
*flow table*, the y axis is the vertical: the fluid moves along the
horizontal direction (*dx*, 0, *dz*) with a speed that depends on the
height *y* only.  The speeds are read from a text file with one line per
height, holding two numbers: the height *y* (the simulation box y
coordinate, distance units) and the fluid speed there
(velocity units).  Blank lines are skipped and text after a '#' is a
comment.  The heights must be strictly increasing and the file must have
at least two lines.  The fluid speed at the center of mass of a body is
interpolated linearly between the table lines; below the first height it
is zero and above the last height it is the speed of the last line.  For
example:

.. parsed-literal::

   # y (cm)   u (cm/s)
   0.0        0.0
   0.5        49.0
   1.0        66.0
   5.0        105.0

With *buoyancy* = *yes* (the default), the force :math:`-\rho_f V \mathbf{g}` is also
added to each body, using the gravity vector that fix rigid/abrade obtains
through its *gravity* keyword, which is then required: without it this fix
stops with an error, so a run without gravity must use *buoyancy* = *no*.
The body is assumed
to be fully submerged and of uniform density, so no torque results.
Buoyancy does not depend on the flow and is added even without relative
velocity.

With *lift* = *yes* (the default) and *flow table*, the shear lift force of
Wiberg and Smith :ref:`(Wiberg) <Wiberg>` (their eq. 11) is also added:

.. math::

   F_L = \tfrac{1}{2}\rho_f C_L \frac{\pi d^2}{4}
         \left(|\mathbf{u}_T - \mathbf{v}_{cm}|^2 - |\mathbf{u}_B - \mathbf{v}_{cm}|^2\right)
       = \tfrac{1}{2}\rho_f C_L \frac{\pi d^2}{4}
         (u_T - u_B)(u_T + u_B - 2 v_\parallel)

where :math:`\mathbf{u}_T` and :math:`\mathbf{u}_B` are the fluid
velocities at the top and the bottom of the body, both relative to the body
velocity as in Wiberg and Smith.  The body is treated as its
volume-equivalent sphere: the top and bottom are at :math:`y_{cm} \pm d/2`,
where the speeds :math:`u_T` and :math:`u_B` are interpolated in the table
as above, and the area is :math:`\pi d^2/4`.  Because the table velocities
all point along the flow direction, only the component
:math:`v_\parallel` of the body velocity along the flow enters (the second
form, which is the one evaluated).  The lift is positive (upwards) for a
body slower than the mean of :math:`u_T` and :math:`u_B`, and negative for
a faster one.  The force acts along +y, the direction of the velocity
gradient, as in Krecic and Hanes :ref:`(Krecic) <Krecic>`; Wiberg and Smith
only state that the lift is normal to the flow.  It is added to the
center-of-mass force only (no torque, no abrasion), also for a body with
no relative velocity at its center of mass (e.g. a body whose center lies
below the first table height but whose top does not).  The default lift
coefficient *cl* = 0.2 is the value Wiberg and Smith derived for this form
from the data of Chepil.  In uniform flow there is no velocity gradient and
the lift is zero; with an explicit *lift* = *yes* and uniform flow this
fix prints a warning, and with *lift* = *no* and *cl* given it warns that
*cl* has no effect.

The lift is a simple model.  The table speed is zero below the first table
height, so a body partly below that height (e.g. sheltered between bed
grains) gets :math:`u_B = 0` and possibly too much lift; measurements show
smaller or negative lift below the bed crest.  Spin (Magnus) lift,
turbulent lift and shape-induced lift are not included.

Output info
"""""""""""

This fix computes a global vector of length 7, which can be accessed by
various :doc:`output commands <Howto_output>`: the total drag force on all
bodies (1-3), the total buoyancy force on all bodies (4-6) and the total
lift force on all bodies (7, its y component, signed), in force
units.  The vector values are "extensive".

This fix also computes a local array with one row per body and 13 columns,
which can be output with :doc:`dump local <dump>`: 1 body ID (atom ID of its
center-of-mass atom), 2 :math:`|u|`, 3 *Re*, 4 :math:`C_D`, 5 :math:`\Phi`,
6 :math:`\Phi_\perp`, 7 :math:`A_\perp`, 8-10 drag force, 11 lift force
(y component, signed), 12 :math:`u_T`, 13 :math:`u_B`.  Without relative
velocity at the center of mass, columns 3, 4 and 6-10 are zero.  Without
lift (*lift* = *no*, or uniform flow), columns 11-13 are zero.  *Re* and
:math:`C_D` are diagnostic only.  The values are those of the last timestep.
Because fix
rigid/abrade first calls this fix in the first timestep, the local array
has no rows at step 0 and the global vector is zero there.  For the same
reason the drag, buoyancy and lift forces are missing from the first half-step
velocity update of every run (see the note in
:doc:`fix rigid/abrade <fix_rigid_abrade>`); this is negligible for a
single run or a few runs.  Use a separate
dump local for this fix: it cannot share one with computes such as
:doc:`compute rigid/local_abrade <compute_rigid_local_abrade>` that have
rows at step 0.

No information about this fix is written to binary restart files.  None of
the :doc:`fix_modify <fix_modify>` options are relevant to this fix.

Restrictions
""""""""""""

This fix is part of the RIGID package and requires the Qhull library.  It
is only enabled if LAMMPS was built with that package.  See the
:doc:`Build package <Build_package>` page for more info.

This fix only works through the *drag* keyword of
:doc:`fix rigid/abrade <fix_rigid_abrade>`, which should also use its
*offset* keyword (see above).  It requires atoms with a radius.  The
fluid velocity is steady; the only lift force is the shear lift above, and
no torques are applied.

Related commands
""""""""""""""""

:doc:`fix rigid/abrade <fix_rigid_abrade>`, :doc:`fix gravity <fix_gravity>`,
:doc:`compute projected/area <compute_projected_area>`

Default
"""""""

The defaults are *buoyancy* = *yes*, *lift* = *yes*, *cl* = 0.2.

----------

.. _Holzer:

**(Holzer)** A. Holzer, M. Sommerfeld, New simple correlation formula for the drag coefficient of non-spherical particles, Powder Technol, 184, 361-365 (2008).

.. _Wiberg:

**(Wiberg)** P. L. Wiberg, J. D. Smith, A theoretical model for saltating grains in water, J Geophys Res, 90(C4), 7341-7354 (1985).

.. _Krecic:

**(Krecic)** M. R. Krecic, D. M. Hanes, An analysis of particle saltation dynamics, Coastal Engineering 1996, 3846-3859 (1996).
