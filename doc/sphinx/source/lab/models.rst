.. include:: ../replaces.txt

.. highlight:: json

.. _lab-models:

Models
======

A model is one ``gf.Model``: variables, modules, terms and conditions
solved together. A new model is created from a module (the **+** button on
the *Models* node), with its variables. The forms of its nodes are listed
in :ref:`lab-ref-nodes`.

Variables
---------

A variable has a name, a mesh, a finite element method (continuous or
discontinuous Lagrange), a degree, and is scalar or vector (as many
components as the dimension)::

  {"name": "u", "mesh": "mesh", "fem": "lagrange", "degree": 2, "components": "dim"}

Modules
-------

A module is a predefined physics acting on variables
(:ref:`lab-ref-modules`):

``heat_conduction``
   heat conduction, of conductivity ``k`` (convected by the flow of an
   ``incompressible_flow`` module of the model with its option ``heat``); conditions
   ``temperature``, ``heat_flux``, ``convection``; macro ``q`` (the heat
   flux). With its option ``"conductivity": "anisotropic"``, ``k`` is a
   matrix (see below).
``linear_elasticity``
   of Young's modulus ``E`` and Poisson's ratio ``nu``, in plane strain or
   plane stress in 2D; conditions ``fixed``, ``displacement``, ``roller``
   (``u.n = 0``, imposed by Nitsche's method, so that it may share nodes with
   a fixed condition), ``traction``, ``pressure``; macros ``eps``, ``sigma``,
   ``von_mises``...
``thermal_expansion``
   coupling of a temperature (a variable of the model, or imported from
   another model) with a linear elasticity module: it adds
   :math:`-\beta\alpha(T - T_{ref})I` to the stress.
``electrostatics``
   the electric potential ``V``, :math:`-\mathrm{div}(\varepsilon_0
   \varepsilon_r \nabla V) = \rho_v`, of relative permittivity ``eps_r``
   (see below).
``electric_currents``
   the electric potential ``V`` of a steady current,
   :math:`-\mathrm{div}(\sigma \nabla V) = Q_j`, of electrical
   conductivity ``sigma_e``; its option ``joule_heating`` heats a heat
   conduction module of the model (see below).
``magnetostatics``
   the potential ``A`` (2D), :math:`-\mathrm{div}((\nabla A -
   B_r^\perp)/(\mu_0\mu_r)) = J_z`, of relative permeability ``mu_r``
   (possibly of :math:`|B|`) and remanent flux density ``B_r`` (magnets);
   the forces on the parts (see below).
``eddy_currents``
   the potential ``Ar`` + i ``Ai`` (2D, time harmonic),
   :math:`-\mathrm{div}(\nabla A/(\mu_0\mu_r)) = J_z + \sigma_e(-i\omega A + U)`;
   the conductors of given currents, their impedance, the Joule heat
   (induction heating), the mean forces (see below).
``incompressible_flow``
   the velocity ``u`` and the pressure ``p`` of an incompressible
   Newtonian fluid (Navier-Stokes, or Stokes), of density ``rho`` and
   dynamic viscosity ``mu`` (see below).
``pde``
   a partial differential equation of a scalar or vector unknown, in
   coefficient or general form, of order 0, 1 or 2 in time (see below).

The form of a module is in sections, opened or closed by a click on their
title: *Equation* (the equation it solves, with the options which change
it: isotropic or anisotropic, plane strain or stress), *Variable* (the
variables of the model it acts on), *Parameters* (its **properties** and its
**source** :math:`f`, edited there) and *GWFL terms* (the terms that the
script adds for it, closed by default). A section opened or closed stays so
for the other modules; a section with a wrong field is shown open. The
properties are given per domain selection (*Add a domain
for k*: the last one listed wins), by a value (a number or an expression,
possibly of the variables: a conductivity ``k(T)`` makes the model
nonlinear) or by a material. The source is 0 by default, a value or an
expression of the coordinates, the time, the variables (a source ``f(T)``,
or depending on another variable: the script adds it as a term, linear when
it is affine, so that its dependence is kept; the same for the values of
the flux, traction, pressure, convection and Robin conditions); *Add a domain for f*
gives sources on domain selections, which add up. Editing the domain or the
value of a property or of a source shows its domain in the view, where the
regions clicked are added to it (or removed). The **conditions** (nodes
below the module) apply on boundary selections. A boundary without condition is free (zero flux, zero
traction). The interface warns when nothing fixes the solution (no imposed
temperature, no displacement constraint).

Anisotropic properties
----------------------

.. image:: images/anisotropic.png
   :width: 100%
   :alt: The temperature in a fibre composite plate: isotherms along the fibres

Some properties are tensors for an option of their module: the
conductivity of a heat conduction module with ``"conductivity":
"anisotropic"`` is a matrix of the dimension of the space. Each of its
values is then ``[a, b; c, d]`` (by rows, as in GWFL), a matrix parameter, a
GWFL matrix expression, a list of rows in the file, or a number, standing
for that number times the identity; a material may give a matrix too.
Choosing ``anisotropic`` in the form of the module turns the numbers into
the matrices they stand for (``1`` becomes ``[1, 0; 0, 1]``), the field
being labelled as a matrix; back to ``isotropic``, a multiple of the
identity becomes a number again (an expression is left as it is). In
``examples/anisotropic_plate.gflab``, the conductivity tensor of a fibre
composite is built from the direction ``d`` of the fibres:

.. code-block:: text

  {"name": "K", "value": "[k1*sqr(d(1)) + k2*sqr(d(2)), (k1 - k2)*d(1)*d(2);
                           (k1 - k2)*d(1)*d(2), k1*sqr(d(2)) + k2*sqr(d(1))]"}

The heat conduction module can be *unfolded* (tree action) into the
equivalent terms and generic conditions, a starting point to write a
variant.

.. _lab-models-electrostatics:

Electrostatics module
---------------------

The ``electrostatics`` module computes the electric potential :math:`V` of
a static distribution of charges,

.. math::

   -\mathrm{div}(\varepsilon_0 \varepsilon_r \nabla V) = \rho_v, \qquad
   E = -\nabla V, \qquad D = \varepsilon_0 \varepsilon_r E,

in SI units: :math:`\varepsilon_0 = 8.8541878128\,10^{-12}` F/m (the data
``eps0`` of the model), the relative permittivity ``eps_r`` (a property: a
number, or a matrix with ``"permittivity": "anisotropic"``; the materials of
the library give it for the insulators), the volume charge density
:math:`\rho_v` (its source, C/m³). The macros ``E_field`` and ``D_field``
are the fields, exported as ``electric_field`` and
``electric_displacement``. Its conditions:

- ``potential``: the potential of a conductor, :math:`V = V_0`;
- ``ground``: :math:`V = 0`;
- ``surface_charge``: a charge density on the boundary,
  :math:`-D\cdot n = \sigma_s` (C/m²); a boundary without condition has
  no charge, :math:`D\cdot n = 0` (a plane of symmetry, an insulator);
- ``floating``: a conductor of unknown potential, constant on its boundary,
  and of given total charge ``charge`` (C, 0 for an isolated conductor).
  The script adds a scalar unknown, its potential, and a multiplier on its
  boundary (:math:`D\cdot n`); its potential is in the results
  (``potentials``).

At least one ``potential`` or ``ground`` condition fixes the potential (a
floating conductor alone leaves it defined up to a constant). The results
give the energy :math:`W = \frac12\int D\cdot E` (``electric_energy``)
and the charge of each conductor (``charges``, by its selection),
:math:`Q = -\int_\Gamma D\cdot n`, computed from the equation tested by
the function equal to 1 on the nodes of the conductor and 0 elsewhere: as
accurate as the energy (the flux :math:`D\cdot n` integrated on the
boundary is less). A capacitance follows: :math:`C = Q/\Delta V = 2W/\Delta
V^2`. The equation is written divided by :math:`\varepsilon_0` in the
script (its matrix of order 1), so are the sources. In 2D, the quantities
are per unit length along :math:`z`. ``examples/coax_cable.gflab`` computes
the capacitance of a coaxial cable.

.. _lab-models-electric_currents:

Electric currents module
------------------------

The ``electric_currents`` module computes the electric potential :math:`V`
of a steady (direct) current in a conductor,

.. math::

   -\mathrm{div}(\sigma \nabla V) = Q_j, \qquad E = -\nabla V, \qquad
   J = \sigma E,

of electrical conductivity :math:`\sigma`, the property ``sigma_e``
(``sigma`` is the stress of the elasticity module; S/m: a number, or a matrix with
``"conductivity": "anisotropic"``; the metals of the library give it), and
of current source :math:`Q_j` (A/m³, its source, usually zero). The macros
``E_field``, ``J_field`` and ``Q_joule`` (:math:`J\cdot E`, the heat
produced, W/m³) are exported as ``electric_field``, ``current_density``
and ``joule_heat``.
Its conditions:

- ``potential``: an electrode at the potential :math:`V_0`;
- ``ground``: :math:`V = 0`;
- ``current_density``: a current density entering through the boundary,
  :math:`-J\cdot n = j` (A/m²); a boundary without condition is insulated,
  :math:`J\cdot n = 0`;
- ``terminal``: an electrode of unknown potential, constant on its boundary,
  through which a given total current ``current`` (A) enters. As for a
  floating conductor of the electrostatics module, the script adds a scalar
  unknown, its potential (in the results, ``potentials``), and a multiplier
  on the boundary.

At least one ``potential`` or ``ground`` condition fixes the potential. The
results give the Joule power :math:`P = \int J\cdot E` (``joule_power``)
and the current through each electrode (``currents``, by its selection,
positive when entering), computed as the charges of the electrostatics
module. A resistance follows, :math:`R = \Delta V/I = \Delta V^2/P`. The
equation is divided in the script by the mean conductivity of the domain,
so is the source (the conductivity of a metal, :math:`10^7` S/m, would
otherwise make the residual of Newton's method that of the round-off). In
2D, the currents and the power are per unit length along :math:`z`.

With ``"joule_heating": "heat_conduction"``, the Joule heat ``Q_joule`` is
a source of the heat conduction module of the same model, whose
temperature is then a variable of the model: the conductivity may depend on
it, ``sigma0/(1 + alpha_R*(T - T0))`` for instance (the resistivity of a
metal increasing linearly), the problem being then solved by Newton's
method. ``examples/busbar_joule.gflab`` heats a copper bar.

.. _lab-models-magnetostatics:

Magnetostatics module
---------------------

The ``magnetostatics`` module computes the magnetic field of steady
currents and of permanent magnets in 2D, in a plane section (the fields
independent of :math:`z`). The vector potential is :math:`A\,e_z`, its
component :math:`A` the variable of the module (Wb/m), and

.. math::

   B = \mathrm{curl}(A\,e_z) = \left(\frac{\partial A}{\partial y},
   -\frac{\partial A}{\partial x}\right), \qquad
   H = \frac{B - B_r}{\mu_0\mu_r}, \qquad \mathrm{curl}\,H = J_z, \qquad
   \text{that is} \quad
   -\mathrm{div}\left(\frac{\nabla A - B_r^\perp}{\mu_0\mu_r}\right) = J_z,

:math:`B_r^\perp = (-B_{r,y}, B_{r,x})`, in SI units:
:math:`\mu_0 = 1.25663706212\,10^{-6}` H/m (the data ``mu_0`` of the
model), the relative permeability ``mu_r`` (a property), the remanent flux
density ``B_r`` (a vector property, T, zero but in the permanent magnets,
whose ``mu_r`` is then their recoil permeability, close to 1), the current
density :math:`J_z` (its source, A/m², positive out of the plane). The
permeability of an iron may depend on :math:`|B|`, the macro ``B_norm``:
``1 + 999/(1 + pow(B_norm/1.5, 6))`` saturates above 1.5 T, for instance
(the problem is then solved by Newton's method; :math:`H = B/(\mu_0\mu_r)`
should increase with :math:`B`). The macros ``B_field`` and ``H_field``
are exported as ``magnetic_flux_density`` and ``magnetic_field``. The
isolines of :math:`A` are the flux lines (:math:`B` is tangent to them),
and the flux between two points, per unit length, is the difference of the
values of :math:`A`. Its conditions:

- ``flux_line``: :math:`A = 0`, the boundary is a flux line (:math:`B`
  tangent): the far boundary of the air around a device, a plane of
  antisymmetry;
- ``potential``: :math:`A = A_0` (:math:`A = -B_0 x`: a uniform field
  :math:`B_0` along :math:`y`);
- ``surface_current``: a current density on the boundary,
  :math:`-n\times H = K_z` (A/m), with no field outside; a boundary
  without condition has :math:`n\times H = 0`, :math:`B` normal to it (a
  plane of symmetry, the face of an iron of infinite permeability).

At least one ``flux_line`` or ``potential`` condition fixes the potential.
The results give the energy :math:`W = \frac12\int H\cdot B`
(``magnetic_energy``, for linear materials without magnets), the mean of
:math:`A` on each domain of a source (``mean_A``: the flux linking a turn
of a coil is the difference of the means on its two sides; with :math:`N`
turns and a current :math:`I`, :math:`J_z = NI/S`, its inductance is
:math:`N(\bar A_+ - \bar A_-)/I`), and the force and the torque about the
origin (``forces``, ``torques``, by selection) on each part: the domain
selections of its properties and sources but ``all``. They come from the
Maxwell stress tensor of the air, :math:`T = (B\otimes B - \frac12|B|^2
I)/\mu_0`, as :math:`F = -\int T\nabla\varphi` and :math:`\tau = -\int
x\times T\nabla\varphi`, :math:`\varphi` equal to 1 on the nodes of the
part and 0 elsewhere: the integral of :math:`T n` around the part, on the
layer of elements that surrounds it, as accurate as the energy (the virtual
work). A part should then be surrounded by air (no current, :math:`\mu_r`
= 1), not touch another one. Two wires of opposite currents repel each other
by :math:`\mu_0 I^2/(2\pi d)` per unit length, and the torque on a
magnet in a uniform field is :math:`m B_0`: both found within
:math:`4\,10^{-4}` (``tests/test_magnetostatics.py``). The equation
is written multiplied by :math:`\mu_0` in the script (its matrix of order
1), so are the sources. The quantities are per unit length along :math:`z`.
``examples/electromagnet.gflab`` computes the force of an electromagnet on
its armature.

.. _lab-models-eddy:

Eddy currents module
--------------------

The ``eddy_currents`` module computes the magnetic field of alternating
currents and the currents it induces in the conductors, in 2D (a plane
section) and in the time harmonic regime: the fields are phasors, a
quantity :math:`a(t) = \mathrm{Re}(\hat a\,e^{i\omega t})`, :math:`\omega =
2\pi f` (``frequency``: :math:`f` in Hz). With :math:`A = A_r + iA_i` the
potential (the variables ``Ar`` and ``Ai``, its real and imaginary parts),

.. math::

   -\mathrm{div}\left(\frac{\nabla A}{\mu_0\mu_r}\right) = J_z + \sigma_e E,
   \qquad E = -i\omega A + U,

:math:`\sigma_e` the electrical conductivity (a property, 0 in the air and
the coils), :math:`J_z` the amplitude of the current density in the coils
(its source, with its ``phase`` in degrees, :math:`J_z e^{i\varphi}`:
polyphase coils), :math:`U` the voltage per unit length of a
conductor (its source along :math:`z`, uniform on it). GWFL is real: the
script writes the real and imaginary parts of the equation, two coupled
real equations (``B_re``, ``B_im``, ``E_re``, ``E_im`` the parts of
:math:`B = \mathrm{curl}(A\,e_z)` and :math:`E`). The relative permeability
``mu_r`` may depend on ``B_norm``, :math:`(|B_r|^2 + |B_i|^2)^{1/2}`: an
effective permeability, an approximation of a saturation (the transient
eddy currents describe it exactly). Its conditions: ``flux_line``,
``potential`` and ``surface_current`` as in magnetostatics (of phase 0),
and ``conductor``, on a domain: :math:`U` is an unknown of the conductor
(two of the problem), such that its net current :math:`\int\sigma_e E` is
:math:`I e^{i\varphi}` (``current``, the amplitude, along :math:`z`;
``phase`` in degrees). A conducting domain without such a condition has
:math:`U = 0`: its net current is free (a conductor short-circuited at its
ends); an isolated conductor needs one, with a zero current. Without a
flux line or an imposed potential, the conductivity fixes the potential.
The results give the extreme values of ``Ar`` and ``Ai``, the mean Joule power (``joule_power``, of the mean Joule
heat :math:`\frac12\sigma_e|E|^2`, the macro ``Q_joule``), on each
conductor its voltage per unit length ``U`` (its parts), its losses, and
with a current its impedance per unit length :math:`Z = U/I`, as its
resistance (:math:`\Omega`/m) and its inductance (:math:`X/\omega`, H/m),
and the mean forces and torques on the parts, from the mean Maxwell stress
:math:`\frac{1}{2\mu_0}(B_r\otimes B_r + B_i\otimes B_i - \frac12(|B_r|^2 +
|B_i|^2)I)` (as in magnetostatics; the parts: the domain selections of the
properties, the sources and the conductors). The option ``joule_heating``
makes the mean Joule heat a source of the heat conduction of the model
(the induction heating). Exported: the parts of :math:`B` and of the eddy currents
:math:`\sigma_e E`, their amplitudes, the Joule heat.

``tests/test_eddy_currents.py`` checks the skin effect in a plate (the
analytical losses within :math:`2\,10^{-3}`), the phase of a source, the impedance of a round wire
of radius :math:`2\delta` (the Bessel functions: :math:`R_{ac}/R_{dc}` =
1.265, its resistance and inductance within :math:`5\,10^{-3}`), the mean
force between two conductors of opposite currents and the induction
heating of the plate (the heat flowing out, the Joule power).

.. _lab-models-flow:

Incompressible flow module
--------------------------

The ``incompressible_flow`` module computes the velocity :math:`u` and the
pressure :math:`p` of an incompressible Newtonian fluid,

.. math::

   \rho\left(\frac{\partial u}{\partial t} + (\nabla u)\,u\right)
   - \mathrm{div}\,\sigma = f, \qquad \mathrm{div}\,u = 0, \qquad
   \sigma = -p I + 2\mu D(u), \quad D(u) = \frac{\nabla u + \nabla u^T}{2},

of density ``rho`` (kg/m³) and dynamic viscosity ``mu`` (Pa·s; the fluids
of the library give both), the volume force :math:`f` its source (N/m³,
:math:`\rho g` for the gravity). With ``"convection": "stokes"``, the
convection term :math:`(\nabla u)\,u` is left out: a creeping flow, a
linear problem, the density then only needed in time; otherwise (the
default, ``navier_stokes``) the problem is solved by Newton's method. The
module acts on two variables of the model, created with it: the velocity
(``variable``, a vector of degree 2) and the pressure (``pressure``, a
scalar of degree 1): the Taylor-Hood elements, stable (the degree of the
velocity must be above that of the pressure, unless the flow is stabilized,
see below). The macros ``strain_rate``
(:math:`D(u)`), ``sigma_f`` (:math:`\sigma`) and ``vorticity`` (the curl of
:math:`u`, a scalar in 2D, a vector in 3D, exported) can be used in the
expressions. Its conditions:

- ``wall``: :math:`u = 0` (no-slip);
- ``velocity``: an imposed velocity (an inlet, a moving wall); an
  expression of the coordinates and of the time, ``[4*Um*y*(H-y)/sqr(H), 0]``
  for a parabolic profile;
- ``slip``: :math:`u\cdot n = 0` without tangential stress (a plane of
  symmetry, a free surface that does not move), imposed by Nitsche's method;
- ``pressure``: an outlet, :math:`\mu \nabla u\, n - p n = -p_0 n`
  (the "do-nothing" condition: a developed flow leaves the domain unchanged,
  the Poiseuille flow being exact);
- ``traction``: an imposed stress vector, :math:`\sigma n = g`.

A boundary without condition is a ``traction`` with :math:`g = 0`. When
the velocity is imposed on the whole boundary (a closed cavity), the
pressure is only defined up to a constant: the script then fixes it at a
node (a multiplier of a single node: the mean as a constraint would fill
the factorization of the matrix), then sets its mean to zero after the
solve. The results give the maximum velocity, the extreme
pressures, the flow rate :math:`\int_\Gamma u\cdot n` through each
boundary of imposed velocity, pressure or traction (``flow_rates``,
positive when leaving), and the force of the fluid on each boundary of
imposed velocity (``forces``, :math:`-\int_\Gamma \sigma n`, a vector),
computed as the charges of the electrostatics module from the momentum
equation tested by the functions equal to :math:`e_k` on its nodes (much
more accurate than the stress integrated on the boundary; at a node shared
with another boundary of imposed velocity, the force is split between both).

In time (a transient solver), the velocity has a time derivative of the
first order, the pressure none: the implicit schemes only (theta-method,
BDF2). The Newton iterations start from the solution of the previous step;
a stationary Navier-Stokes flow, from zero: at higher Reynolds numbers, a
transient solver run up to the steady state helps them converge.

With ``"stabilization": "supg_pspg"``, the script adds to the equations
the residual of the momentum equation,
:math:`r = \rho(\partial u/\partial t + (\nabla u)\,u) + \nabla p -
\mu\Delta u - f` (the macro ``res_flow``; :math:`\mu\Delta u` from
degree 2, for :math:`\mathrm{div}\,2\mu D(u)`, :math:`\mu` constant on
each element), tested on each element by :math:`\tau(\rho(\nabla v)\,u -
\nabla q)`, :math:`v` and :math:`q` the test functions of the velocity and
of the pressure (SUPG, which stabilizes a dominant convection, and PSPG,
which makes equal degrees stable: P1/P1, P2/P2), and a grad-div term
:math:`\tau_C\rho\,\mathrm{div}\,u\,\mathrm{div}\,v` (better mass
conservation), with

.. math::

   \tau = \frac{\tau_M}{\rho}, \quad
   \tau_M = \left(\frac{4}{\Delta t^2} + \frac{4|u|^2}{h^2}
   + 9\left(\frac{4\nu}{h^2}\right)^2\right)^{-1/2}, \quad
   \tau_C = \frac{h^2}{4 d\,\tau_M}

(``tau_flow``; :math:`\nu = \mu/\rho`, :math:`h` the size of the element
over the degree of the velocity, :math:`d` the dimension, the first term in
time only, the second with the convection only). The method is consistent:
the exact solution satisfies the stabilized equations, the Poiseuille flow
stays exact with P2 elements. With P1/P1 elements, the viscous term of the
residual vanishes, and the pressure converges at first order only. The
stabilization makes the flow somewhat more diffusive on a coarse mesh: on
the cylinder of the example, the drag coefficient 5.590 with P2/P1, 5.581
with P2/P2, 5.601 with P1/P1 (for 5.579 without).

The option ``heat`` couples the flow with the ``heat_conduction`` module
of the same model (its temperature :math:`T`, solved together with the
flow by Newton's method):

- ``convection``: the heat is carried by the flow (forced convection), the
  term :math:`\rho c_p\, u\cdot\nabla T` added to the heat equation, its
  density (that of the fluid, the same data ``rho``) and its heat capacity
  ``cp`` then needed; with the stabilization of the flow, the heat equation
  gets its SUPG term too, :math:`\tau_T (u\cdot\nabla w)` times its
  residual, :math:`\tau_T` as :math:`\tau_M` with the thermal diffusivity
  :math:`\kappa = k/(\rho c_p)` for :math:`\nu` (the macro ``tau_heat``;
  the temperature does not then oscillate at the boundary layers that the
  mesh does not resolve);
- ``boussinesq``: besides, the buoyancy (natural convection), the volume
  force :math:`-\rho\beta(T - T_{ref})\,g`, of volumetric thermal
  expansion coefficient ``beta`` (a property, 1/K), gravity ``gravity``
  (a vector, :math:`[0, -9.81]` by default, along :math:`-z` in 3D) and
  reference temperature ``T_ref`` (Boussinesq's approximation: the density
  varies with the temperature in this term only; the pressure is that
  without the hydrostatic part :math:`\rho\, g\cdot x`).

``examples/cylinder_flow.gflab`` is
the benchmark 2D-1 of Schäfer and Turek, the flow around a cylinder in a
channel at :math:`Re = 20`: its drag and lift coefficients
:math:`2F/(\rho U^2 D)` (500 times the components of the force on the
cylinder), 5.5795 and 0.0106, within :math:`10^{-3}` on the mesh of the
example. ``examples/cylinder_wake.gflab``, the benchmark 2D-2, is the
same flow at :math:`Re = 100`, in time: the von Kármán vortex street.

Turbulence: the k-epsilon and k-omega SST models
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``"turbulence": "k_epsilon"`` (and the stabilization), the flow is
turbulent, described by its mean (Reynolds averaged) velocity and pressure
and by the standard k-epsilon model of Launder and Spalding: the turbulent
kinetic energy :math:`k` (m²/s²) and its dissipation rate
:math:`\varepsilon` (m²/s³) give a turbulent viscosity
:math:`\mu_t = \rho C_\mu k^2/\varepsilon` (the macro ``mu_t``), added to
:math:`\mu` in :math:`\sigma` (``mu_eff``; the pressure includes
:math:`2\rho k/3`), and

.. math::

   \rho\left(\frac{\partial k}{\partial t} + u\cdot\nabla k\right)
   - \mathrm{div}\left(\left(\mu + \frac{\mu_t}{\sigma_k}\right)\nabla k\right)
   = P - \rho\varepsilon, \qquad
   \rho\left(\frac{\partial \varepsilon}{\partial t} + u\cdot\nabla \varepsilon\right)
   - \mathrm{div}\left(\left(\mu + \frac{\mu_t}{\sigma_\varepsilon}\right)\nabla \varepsilon\right)
   = \left(C_1 P - C_2\rho\varepsilon\right)\frac{\varepsilon}{k},

:math:`P = 2\mu_t D(u):D(u)` the production, :math:`C_\mu` = 0.09,
:math:`C_1` = 1.44, :math:`C_2` = 1.92, :math:`\sigma_k` = 1,
:math:`\sigma_\varepsilon` = 1.3 (data of the model: ``C_mu``,
``C1_eps``, ``C2_eps``, ``sigma_k``, ``sigma_eps``). With the option
``"production": "kato_launder"``, :math:`P = \mu_t S\Omega` (the limiter of
Kato and Launder, :math:`S^2 = 2D(u):D(u)`, :math:`\Omega^2 = 2W(u):W(u)`,
:math:`W` the rotation rate): no production where the flow is a pure
strain, as at a stagnation point, where the standard model overproduces
:math:`k`. The module creates
two more variables, of degree 1, the logarithms ``lnk`` and ``lneps`` of
:math:`k` and :math:`\varepsilon`: positive by construction, whatever
Newton's iterations do (dividing each equation by its unknown,
:math:`\mathrm{div}(a\nabla k)/k = \mathrm{div}(a\nabla \ln k) +
a|\nabla \ln k|^2`); :math:`k`, :math:`\varepsilon` and :math:`\mu_t`
are exported (``k_turb``, ``eps_turb``, ``mu_t``). Both equations get
their SUPG term, as the heat (:math:`\tau` with the diffusivity
:math:`(\mu + \mu_t/\sigma)/\rho`).

The walls (``wall``) are treated by wall functions, as in most codes: the
mesh does not resolve the viscous sublayer; its boundary is taken at the
distance :math:`\delta_w` from the wall, half the height of the elements
there, at least 11.06 viscous lengths (``delta_w``), where the velocity
follows the log law :math:`u^+ = \ln(\delta_w^+)/\kappa + B`
(:math:`\kappa` = 0.41, :math:`B` = 5.2): :math:`u\cdot n = 0` (by
Nitsche's method), the friction :math:`\rho u_\tau u/u^+` with
:math:`u_\tau = C_\mu^{1/4}k^{1/2}`, :math:`\nabla k\cdot n = 0`,
:math:`\varepsilon = C_\mu^{3/4}k^{3/2}/(\kappa\delta_w)`. The mesh
there should then not be too fine (the first nodes at :math:`y^+` of 30
to some hundreds). At an imposed velocity (an inlet), :math:`k =
\frac{3}{2}(IU)^2` and :math:`\varepsilon = C_\mu^{3/4}k^{3/2}/l`,
:math:`U` the mean of :math:`|u|` there, :math:`I` the turbulence
intensity (``intensity``, 0.05 by default) and :math:`l` its length scale
(``length_scale``, about 7 % of the hydraulic diameter); the reference
velocity ``U_ref`` gives the first values of :math:`k` and
:math:`\varepsilon` everywhere. Outlets, slip conditions: zero normal
gradients. With the heat convected, its conductivity gets the turbulent
part :math:`c_p\mu_t/Pr_t`, :math:`Pr_t` = 0.85.

The steady state is reached in time: Newton's method alone does not
converge from the first values. A transient solver (implicit Euler, steps
of about the time the flow takes to cross some elements), the inflow
ramped up in time (``min(1, t/10)*...``), runs until nothing changes. Like any k-epsilon model, it is fair for
attached flows, less so for separated ones: on a plane channel at
:math:`Re = 10^5` (on its height), the developed flow has a friction
coefficient of 0.0036 with 10 elements across (0.0038 with 20, 20 to 30
heights from the inlet, nearly developed), for 0.0041 by the correlation
of Dean; behind a backward-facing step, the reattachment is at 5.3 step
heights (5.25 with Kato-Launder), the experiment at 6.26 (the k-epsilon
models are known to find it too short).

With ``"turbulence": "k_omega_sst"``, the model is the k-omega SST of
Menter (in its 2003 form): :math:`\varepsilon` is replaced by the specific
dissipation rate :math:`\omega` (1/s, the variable ``lnomega``, its
logarithm, :math:`\omega` exported as ``omega_turb``),

.. math::

   \rho\left(\frac{\partial k}{\partial t} + u\cdot\nabla k\right)
   - \mathrm{div}\left(\left(\mu + \sigma_k\mu_t\right)\nabla k\right)
   = \tilde P - \beta^*\rho\omega k, \qquad
   \rho\left(\frac{\partial \omega}{\partial t} + u\cdot\nabla \omega\right)
   - \mathrm{div}\left(\left(\mu + \sigma_\omega\mu_t\right)\nabla \omega\right)
   = \gamma\rho S^2 - \beta\rho\omega^2
   + 2(1 - F_1)\rho\sigma_{\omega 2}\frac{\nabla k\cdot\nabla\omega}{\omega},

:math:`\mu_t = \rho a_1 k/\max(a_1\omega, SF_2)`, :math:`\tilde P =
\min(\mu_t S^2, 10\beta^*\rho\omega k)`; the coefficients
:math:`\sigma_k`, :math:`\sigma_\omega`, :math:`\beta`, :math:`\gamma`
blend those of a k-omega model near the walls and those of a k-epsilon
model away, by the function :math:`F_1` (``F1_sst``), of the distance to
the walls. That distance (``wall_dist``, exported) is computed first, by a
Poisson problem: :math:`-\Delta\varphi = 1`, :math:`\varphi = 0` on the
walls, :math:`y = \sqrt{|\nabla\varphi|^2 + 2\varphi} -
|\nabla\varphi|` (exact for a plane wall). Constants: :math:`\beta^*` =
0.09, :math:`a_1` = 0.31, :math:`\sigma_{k1}` = 0.85, :math:`\sigma_{k2}` = 1,
:math:`\sigma_{\omega 1}` = 0.5, :math:`\sigma_{\omega 2}` = 0.856,
:math:`\beta_1` = 0.075, :math:`\beta_2` = 0.0828, :math:`\gamma_1` = 5/9,
:math:`\gamma_2` = 0.44 (``beta_star``, ``a1``, ``sigma_k1``...). The
wall functions are those above, with :math:`\omega =
u_\tau/(\sqrt{\beta^*}\kappa\delta_w)` at the walls, :math:`\omega =
\varepsilon/(\beta^* k)` at the inlets. Its friction on the channel above
is 0.0038 (10 elements across), and it finds the reattachment behind the
step at 6.5 step heights (``examples/backward_step.gflab``): the SST model
is meant for the separated flows.

.. _lab-models-pde:

PDE module
----------

The ``pde`` module solves an equation given by its coefficients:

.. math::

   m \frac{\partial^2 u}{\partial t^2} + d \frac{\partial u}{\partial t}
   - \mathrm{div}(K \nabla u + b\, u - j) + v\cdot\nabla u + r u = f,

of coefficients ``K`` (the diffusion: a number or, with ``"diffusion":
"anisotropic"``, a matrix), ``b`` (a conservative convection, a vector),
``j`` (a given flux, a vector), ``v`` (the convection velocity, a vector),
``r`` (a reaction), ``d`` and ``m``, or in general form
(``"form": "general"``),

.. math::

   m \frac{\partial^2 u}{\partial t^2} + d \frac{\partial u}{\partial t}
   - \mathrm{div}\,F = f,

of flux ``F``: any expression of ``u`` and of its gradient,
``(1 + sqr(u))*Grad_u`` for instance (the model is then nonlinear, solved
by Newton's method). The coefficients are properties, given per domain
selection, and the expressions may depend on the coordinates, the time and
the variables; a zero coefficient adds no term to the script. The equation
shown in the form of the module has all the terms of its form and of its
order in time, whatever the values of the coefficients (and whatever the
global solvers, which decide whether it is solved in time). In the
expressions, the coefficients take the name of the unknown (given in the
help of their fields): ``K_u``,
``v_u``, ``F_u``... for an unknown ``u`` (renamed with it), so that they do
not clash with the parameters (a parameter ``r`` may be the value of
``r``) and that two PDEs of a model, on two unknowns, have their own
coefficients.

Its options:

- ``unknown``: ``scalar``, or ``vector`` (as many components as the
  dimension: changing it changes the variable). For a vector, ``K`` is the
  same for each component (a number or a matrix applied to the gradient of
  each one), ``r``, ``d``, ``m`` are matrices (a number standing for its
  multiple of the identity) coupling the components, ``j`` and ``F`` are
  matrices (a row per component, as ``Grad_u``), and there is no ``b``.
- ``time_order``: ``0``, ``1`` (:math:`d\,\partial u/\partial t`, as the
  heat), ``2`` (:math:`m\,\partial^2 u/\partial t^2`, a wave, and
  :math:`d` a damping, 0 by default). As for the other modules, the order
  is part of the equation, and whether it is solved in time, and with which
  scheme, is chosen in the global solver (:ref:`lab-time-schemes`): a
  stationary solver solves it with zero time derivatives.
- ``stabilization``: ``none`` or ``supg``, for a scalar unknown in
  coefficient form. When the convection dominates (:math:`|v| h / K`
  large, h the size of the elements), the Galerkin solution oscillates;
  SUPG adds to the equation, on each element,
  :math:`\tau\,(v\cdot\nabla w)\,R(u)` with :math:`w` the test function,
  :math:`R(u)` the residual of the equation (its second derivatives from
  degree 2, the gradient of :math:`K` neglected) and
  :math:`\tau = ((2|v|/h)^2 + 9 (4K/h^2)^2)^{-1/2}`, h the size of the
  element divided by the degree of the unknown. It is consistent: the
  exact solution satisfies it.

Its conditions: ``imposed_value``, ``flux`` (:math:`F\cdot n = g`, with
:math:`F = K \nabla u + b\, u - j` in coefficient form, the flux of the
general form otherwise) and ``robin`` (:math:`F\cdot n = g - q u`); a
boundary without condition has a zero flux. The macro ``F_u`` is the flux
in coefficient form, exported as the field ``flux_u`` for a scalar unknown.

A model may have several ``pde`` modules, each one on its own unknown
(*Add pde* in its modules adds one on a new variable): a system of equations,
coupled through their coefficients and sources (a reaction ``r`` of one
of them, a source ``f`` depending on the other unknowns...), solved
together, each unknown with its order in time and its scheme. Their
coefficients do not clash: ``K_u`` and ``K_w`` for two PDEs on ``u`` and
``w``. Its node in the tree reads *PDE on u*.
``examples/convection_diffusion.gflab`` and ``examples/membrane_wave.gflab``
use it.

Materials
---------

*Add from a library* (on the *Materials* node, a menu by category) copies a
material of the built-in library (:ref:`lab-ref-materials`) or of your own
library (``~/.config/getfem_lab/materials.json``, or the file given by
``GETFEM_LAB_MATERIALS``); a material of the model is added to your library
by *Save in my library*. Only the copies are in the model file, with their
origin, and they may be changed. The *Materials* node shows a table of the
materials and of the properties asked by the modules of the file.

Terms
-----

A term is a GWFL weak form integrated on a selection. The terms of a model
sum to zero: a source is written ``"-f*Test_u"``::

  {"name": "extra", "expr": "-q0*Test_T", "selection": "inclusion"}

A term that |gf| does not accept as linear is added as a nonlinear one, and
the model is then solved by Newton's method.

Generic conditions
------------------

Conditions on any variable (:ref:`lab-ref-conditions`): ``dirichlet``
(by simplification, multipliers or penalization), ``normal_dirichlet``,
``neumann``, ``robin``.

Solvers
-------

The solver of a model is ``auto`` (linear or Newton, depending on the
terms), ``linear`` or ``newton``. Newton's method is the one of GetFEM with
a scaled residual norm (see :ref:`ud-model-solvers-scaled`): its residual,
scaled by the diagonal of the tangent matrix, does not depend on the units
of the variables (a temperature and a magnetic potential, a velocity and a
turbulent energy...), and it converges when it is reduced by the relative
tolerance ``rtol`` (:math:`10^{-8}` by default) or is at the rounding
level; full Newton steps first, then damped ones (NLEQ-ERR, NLEQ-RES) if
they fail. ``max_iter`` caps its linear solves (100 by default),
``max_res`` adds an absolute tolerance on the norm of the residual (none by
default). A remark of the solver, a convergence at the rounding level for
instance, is in the ``notes`` of the results of the model, and the history
of the solve (the last one, in time) in its ``newton``: for each step, its
method, the residual and the scaled residual after it, the norm of the
Newton direction, the fraction of it taken, the evaluations of the
residual and the linear solves (see :ref:`ud-model-solvers-scaled`); the
log sums it up ("6 steps (full Newton 6), scaled residual 2.9e+01 to
1.5e-09"). For a linear model, the solve script checks the relative
residual :math:`|KU - F|/|F|` and stops with an explicit error when it
exceeds :math:`10^{-6}` (a singular system); when the system is singular but
compatible, it is solved, with a warning.

The **linear solver** of a model solves its linear systems (the system of a
linear model, the one of each Newton iteration otherwise): ``auto`` (GetFEM's
choice: a direct solver up to a size, then an iterative one), a direct one
(``mumps``, SuperLU if this GetFEM has no MUMPS, with a warning;
``superlu``; ``dense_lu``, for small systems only) or an iterative one with
an incomplete factorization as preconditioner (``cg/ildlt``,
``gmres/ilu``, ``gmres/ilut``, ``gmres/ilutp``). The conjugate gradient
requires a symmetric positive definite system: no multiplier, and no
Dirichlet condition by simplification (it makes the system non
symmetric). For a linear model, the maximum number of iterations of an
iterative solver is at least 10000; when it does not reach the residual
check above, the error says so (choose a direct solver or another
preconditioner).

Several models are solved by a global **solver**: ``sequence`` (in order),
or ``staggered`` (iterated until the relative change of the variables is
below a tolerance, with relaxation). A model takes a variable of another one
by an **import**, on the same mesh for now::

  {"name": "T", "model": "thermal", "variable": "T"}

Without a global solver, the models are solved in an order compatible with
their imports. See ``examples/thermoelastic_plate.gflab``.

**Several global solvers** run one after the other (*Compute*), in the
order of the list. Each one starts from the initial values of the
variables (``"start": "initial"``, the default) or from the state left by
the solver before it (``"start": "previous"``: the values of the variables
and the velocities of those in time; the first solver starts from the
initial values). A static preload, then a dynamics:

.. code-block:: text

  "solvers": [
    {"name": "static", "type": "sequence", "steps": ["beam"]},
    {"name": "preloaded", "type": "transient", "start": "previous", "steps": ["beam"],
     "time": {"end": 0.4, "step": 0.02}, "schemes": {"beam/u": {"type": "newmark"}}}]

The beam starts at the static equilibrium (its initial acceleration, from
the equation, is zero) and stays there. Each solver has its results, in
its folder (``static/``, ``preloaded/``): *Compute* shows those of the last
one, and the results offer those of each solver computed (*Results of the
solver ...*). *Compute this solver* (the menu of a solver) runs one of
them, after those it starts from. A variable may be in time for a solver
and stationary for another: its time derivatives (``Dot_u``) are zero
there. The script then has a function per solver; ``python script.py``
runs them all, ``python script.py --solver preloaded`` one of them (after
those it starts from).

A step may also solve **some of the variables of a model**: ``"model/u"``
(or ``"model/u,p"``) solves ``u`` (and ``p``), the other variables of the
model being given, their current values (a partial resolution). A coupled
model can thus be solved in sequence, ``["coupled/T", "coupled/u"]`` (a
one-way coupling: the temperature, then the displacement it causes), or by
staggered iterations between its variables, without splitting it into
several models; each variable of a model is solved by one step at least.
The *Steps* of the solver offer each model and each variable of a model
that has several. In the script, the given variables are disabled during
the step (``disable_variable``), with the multipliers of their Dirichlet
conditions; a disabled variable is a data: its coupling terms go to the
right-hand side.

The properties of the modules are data of the model: a property given by
two modules of a model (the density ``rho`` of a heat conduction and of an
elasticity) is the same data, defined once (the two definitions, when both
are used, must be the same).

Transient problems
------------------

A ``transient`` global solver solves its models in time, from a start time
to an end time by a fixed time step::

  {"name": "heating", "type": "transient", "steps": ["heat"],
   "time": {"start": 0, "end": 60, "step": 1}, "save": {"every": 5},
   "coupling": "sequence", "schemes": {"heat/T": {"type": "bdf2"}}}

Whether a variable is solved in time, and how, is a choice of the solver,
not of the physics: the same model may be solved stationary by one solver
and in time by another. The solver lists the variables of its models which
may have a time derivative (those of the modules with one: the temperature
of a heat conduction, first order; the displacement of a linear elasticity,
second order) and gives each one its **time scheme** (``schemes``, keyed by
``model/variable``; its form shows a *Scheme of T* choice for each, and the
parameters of the scheme):

- ``{"type": "stationary"}``: no time derivative, the equation solved at
  each time step (quasi-static: a heat conduction following imposed values
  that depend on the time, an elasticity driven by a temperature in time);
- first order (the heat):

  - ``{"type": "theta", "theta": 1}``: the :math:`\theta`-method,
    :math:`\theta = 1` implicit Euler (the default), :math:`\theta = 1/2`
    Crank-Nicolson;
  - ``{"type": "bdf2", "start": "implicit_euler"}``: BDF2, second order,
    its first step by implicit Euler (the default: monotone) or by
    Crank-Nicolson (``"crank_nicolson"``: a smaller error, but it may
    overshoot when the initial values do not satisfy the conditions);
  - ``{"type": "rk2"}``, ``{"type": "rk4"}``: the explicit Runge-Kutta
    schemes RK2 (Heun) and RK4 (the classical one), second and fourth order
    (:ref:`see below <lab-runge-kutta>`);

- second order (the elastodynamics):

  - ``{"type": "newmark", "beta": 0.25, "gamma": 0.5}``: Newmark's scheme,
    by default the average acceleration (second order, unconditionally
    stable, no numerical damping: the energy is conserved; the default),
    :math:`0 < \beta \le 1/2`;
  - ``{"type": "hht", "alpha": -0.05}``: HHT-:math:`\alpha`
    (Hilber-Hughes-Taylor), :math:`\alpha \in [-1/3, 0]`: second order,
    unconditionally stable, a numerical damping of the high frequencies
    growing as :math:`\alpha` decreases (:math:`\alpha = 0`: the average
    acceleration);
  - ``{"type": "generalized_alpha", "rho_inf": 0.8}``: the
    generalized-:math:`\alpha` scheme (Chung and Hulbert), given by the
    spectral radius at infinity :math:`\rho_\infty \in [0, 1]`: second
    order, unconditionally stable, the optimal damping of the high
    frequencies for a given accuracy of the low ones (:math:`\rho_\infty =
    1`: the average acceleration, no damping; :math:`\rho_\infty = 0`: the
    high frequencies damped at once);
  - the explicit schemes (:ref:`see below <lab-explicit>`), after the
    implicit ones in the menu of the solver, their resolution being
    different (the acceleration solved with the mass matrix only, a time
    step below a stability limit):
  - ``{"type": "explicit_newmark", "gamma": 0.5}``: the explicit Newmark
    scheme (:math:`\beta = 0`; :math:`\gamma = 1/2`: the central
    difference scheme, second order); a Newmark scheme with :math:`\beta =
    0` of an earlier file is made so at its opening;
  - ``{"type": "explicit_generalized_alpha", "rho_b": 0.8}``: the explicit
    generalized-:math:`\alpha` scheme of Hulbert and Chung
    (:ref:`see below <lab-explicit>`), :math:`\rho_b \in [0.3247, 1]`
    the spectral radius at the bifurcation: second order, explicit, a
    numerical damping of the high frequencies as :math:`\rho_b` decreases
    (:math:`\rho_b = 1`: none);
  - ``{"type": "rk4"}``: the explicit Runge-Kutta scheme RK4, on the first
    order system of the displacement and its velocity, fourth order
    (:ref:`see below <lab-runge-kutta>`; RK2 is not offered there: its
    stability region does not contain the imaginary axis, it amplifies the
    undamped oscillations);
  - each with ``"initial_acceleration"``: ``"equation"`` (the default:
    from the equation at the start time, :math:`M a_0 = -G(u_0, v_0,
    t_0)`) or ``"zero"`` (at rest).

In time, the heat conduction adds :math:`\rho c_p \partial T/\partial t`
(the term ``rho*cp*Dot_T*Test_T``), and its properties ``rho`` and ``cp``
are then required; the linear elasticity adds the inertia :math:`\rho
\partial^2 u/\partial t^2` (``rho*u__inertia.Test_u``, see below) and,
optionally, a Rayleigh damping :math:`\alpha_M M + \beta_K K`: its
properties ``rho``, ``alpha_M`` (1/s) and ``beta_K`` (s; 0 by default, no
term then) are then required. These properties are not needed otherwise;
they are given a default value when the variable goes into time. The form
of the module shows where it stands: stationary, or in time with its
scheme, and the equation solved. ``Dot_T``, ``Previous_T``, ``Dot_u``,
``Dot2_u``, ``Previous_Dot_u``... may appear in the terms and the outputs
of the model (at a saved time, ``Dot_u`` and ``Dot2_u`` in an output are
the derivatives at that time: a kinetic energy ``0.5*rho*Dot_u.Dot_u``; at
the start time, a first derivative is the initial one when the scheme
computes it, 0 otherwise). Since every equation is
written at the new time (see :ref:`lab-time-schemes`), variables with
different schemes and stationary variables are solved together without
difficulty, in one model or in coupled ones.

A time step whose Newton iterations do not converge (a load step too large
for a quasi-static nonlinear model, a sharp change in a dynamics) is solved
again in **substeps**: from the state at the start of the step, halved at
each failure, up to ``"substeps"`` times (6 by default, 0: none; the
*Substeps* field of the solver), doubled again after two successes. The
results stay at the time steps; the warnings list the steps cut, and
``results['solver']['substeps']`` gives them with their number of
substeps. In the substeps, BDF2 is replaced by an implicit Euler step (its
two previous values then those of the time steps again); there are none
with an explicit scheme (no Newton iterations, and a stability limit).

- The variables start from their **initial** value (a number or an
  expression of the coordinates and the parameters; 0 by default) and,
  second order in time, their **initial velocity** (``initial_velocity``,
  0 by default).
- The time ``t`` may appear in the expressions (sources, conditions,
  terms): the imposed values depending on it are interpolated again at
  each time step.
- At each time step, the models of the solver are solved in turn
  (``coupling``: ``sequence``) or by staggered iterations (``staggered``,
  with ``max_iter``, ``tolerance``, ``relaxation``), each one taking the
  current variables of the others by its imports; a model without time
  derivative (an elasticity) is then quasi-static.
- The time step is the same for all the variables of a solver.
- The results are saved every ``save.every`` steps and at the end: a |vtu|
  file each (``heat_00005.vtu``...), a ParaView collection ``heat.pvd``,
  and the scalar results (outputs, extrema, and those given per selection:
  the forces of a flow, ``forces.cylinder.x``...) as series of the saved
  times (``series`` in the results, curves in the window); the final values
  are those shown as for a stationary model. A model without |vtu| file
  (``"vtu": null``) saves its series without the fields, at every step
  with ``"save": {"every": 1}``.

See ``examples/plate_heating.gflab`` and ``examples/beam_vibration.gflab``.

.. _lab-time-schemes:

Time schemes: principle and implementation
------------------------------------------

**The principle.** Once discretized in space, a model in time is a system

.. math::

   M \dot U + F(U, t) = 0,

where :math:`M` comes from the time derivative terms (the "mass": :math:`\rho
c_p` for the heat) and :math:`F` gathers all the other terms: conduction,
sources, boundary conditions, nonlinear terms, constraints, the equations
of the stationary variables. The scheme does not touch :math:`F`: at each
time step, the equation is written **at** :math:`t_{n+1}`, as a stationary
problem,

.. math::

   M \dot U_{n+1} + F(U_{n+1}, t_{n+1}) = 0,

and the scheme only gives :math:`\dot U_{n+1}` as a function of the unknown
:math:`U_{n+1}` and of the values of the previous steps. No term of
:math:`F` is weighted one by one (no "dispatcher" of terms): the conditions
are imposed at :math:`t_{n+1}`, a nonlinear model is solved by Newton's
method as in the stationary case, the right-hand side stays as it is. The
schemes of the different variables are thus independent: each variable in
time has its own expression of its derivative, the stationary ones none.

The schemes of first order equations all have the form

.. math::

   \dot U_{n+1} = \frac{c_0 U_{n+1} + c_1 U_n + c_2 U_{n-1}}{\Delta t}
   + c_3 \dot U_n .

- The :math:`\theta`-method, :math:`(U_{n+1} - U_n)/\Delta t = \theta \dot
  U_{n+1} + (1 - \theta) \dot U_n`: :math:`(c_0, c_1, c_2, c_3) = (1/\theta,
  -1/\theta, 0, -(1 - \theta)/\theta)`. Since the equation also held at
  :math:`t_n`, this is the usual :math:`\theta`-method :math:`M (U_{n+1} -
  U_n)/\Delta t + \theta F_{n+1} + (1 - \theta) F_n = 0`. :math:`\theta = 1`
  is the implicit Euler scheme (first order, robust: the default);
  :math:`\theta = 1/2` Crank-Nicolson (second order, but it may oscillate
  with steep initial data); :math:`\theta < 1/2` is only conditionally
  stable.
- BDF2, :math:`\dot U_{n+1} = (3 U_{n+1} - 4 U_n + U_{n-1})/(2 \Delta t)`:
  :math:`(3/2, -2, 1/2, 0)`. Second order and L-stable (no oscillation, it
  damps the fast modes), with an error constant larger than that of
  Crank-Nicolson. It needs two previous values: its first step is an
  implicit Euler one, :math:`(1, -1, 0, 0)` (the default), or a
  Crank-Nicolson one, :math:`(2, -2, 0, -1)`. Both keep the second order:
  the local error of a single step, :math:`O(\Delta t^2)` for implicit
  Euler, :math:`O(\Delta t^3)` for Crank-Nicolson, is made once. Implicit
  Euler is monotone: with initial values that do not satisfy the conditions
  (a temperature imposed at once on a side), Crank-Nicolson overshoots
  (above the imposed value) on its step, then BDF2 damps it.

When the first step needs the initial derivative :math:`\dot U_0`
(:math:`c_3 \neq 0`: :math:`\theta < 1`, BDF2 started by Crank-Nicolson), it is
computed first from the
equation at :math:`t_0` (an implicit Euler step of a tiny time step from the
initial values).

**Second order equations** (the elastodynamics), :math:`M \ddot U + G(U,
\dot U, t) = 0`, :math:`G` gathering all the terms but the inertia
(stiffness, damping, loads, conditions). Newmark's relations give the
acceleration and the velocity at :math:`t_{n+1}` as functions of the
unknown :math:`U_{n+1}` and of :math:`U_n, V_n, A_n`:

.. math::

   A_{n+1} = \frac{U_{n+1} - U_n}{\beta \Delta t^2} - \frac{V_n}{\beta \Delta
   t} - \frac{1 - 2\beta}{2\beta} A_n, \qquad V_{n+1} = V_n + \Delta t
   \left((1 - \gamma) A_n + \gamma A_{n+1}\right),

and Newmark's scheme is the equation written at :math:`t_{n+1}`, :math:`M
A_{n+1} + G_{n+1} = 0`. The generalized-:math:`\alpha` scheme (and HHT,
:math:`\alpha_m = 0`, :math:`\alpha_f = -\alpha`) weights the terms
between the two times:

.. math::

   M \left((1 - \alpha_m) A_{n+1} + \alpha_m A_n\right) + (1 - \alpha_f)
   G_{n+1} + \alpha_f G_n = 0 .

It is written at :math:`t_{n+1}` too, without assembling :math:`G_n` again:
with a **memory** :math:`m_n` such that :math:`G_n = -M m_n`, dividing by
:math:`1 - \alpha_f`,

.. math::

   M \tilde A_{n+1} + G_{n+1} = 0, \qquad \tilde A_{n+1} = \frac{(1 -
   \alpha_m) A_{n+1} + \alpha_m A_n - \alpha_f m_n}{1 - \alpha_f},

and the same equation gives :math:`G_{n+1} = -M \tilde A_{n+1}`: the
memory is updated by :math:`m_{n+1} = \tilde A_{n+1}`. Only the inertia
term changes (its acceleration :math:`\tilde A`, the "modified
acceleration"), :math:`G` is written at :math:`t_{n+1}` as for a
stationary problem; this is exactly the standard scheme, also for a
nonlinear :math:`G` and loads depending on the time (they end up weighted
by :math:`1 - \alpha_f` and :math:`\alpha_f`), provided that the mass
:math:`M` does not change with the time and that the memory starts from
:math:`m_0 = A_0`, the acceleration of the equation at :math:`t_0`. The
parameters: HHT, :math:`\beta = (1 - \alpha)^2/4`, :math:`\gamma = 1/2 -
\alpha`; generalized-:math:`\alpha` from :math:`\rho_\infty`,
:math:`\alpha_m = (2\rho_\infty - 1)/(\rho_\infty + 1)`, :math:`\alpha_f =
\rho_\infty/(\rho_\infty + 1)`, :math:`\gamma = 1/2 - \alpha_m +
\alpha_f`, :math:`\beta = (1 - \alpha_m + \alpha_f)^2/4`.

**The initial acceleration** :math:`A_0` solves :math:`M A_0 = -G(U_0, V_0,
t_0)`: the residual :math:`r = -G` is assembled without inertia at the
initial values, then :math:`(M/\varepsilon^2 + K) \, \delta = r`
(:math:`\varepsilon = 10^{-6} \Delta t`, :math:`K` the tangent matrix of
:math:`G`) gives :math:`\delta = \varepsilon^2 A_0 + O(\varepsilon^4)`,
without any difference of values (no cancellation), the conditions taken
into account by the system. ``"initial_acceleration": "zero"`` starts at
rest instead.

.. _lab-explicit:

**The explicit schemes.** The explicit Newmark scheme (``explicit_newmark``,
Newmark with :math:`\beta = 0`): the displacement at
the new time is then known before the step,
:math:`U_{n+1} = U_n + \Delta t\, V_n + \tfrac{1}{2}\Delta t^2 A_n`, and the
unknown of the step is the acceleration: the equation is still written at
:math:`t_{n+1}`,

.. math::

   M A_{n+1} = -G(U_{n+1}, V^*, t_{n+1}), \qquad
   V^* = V_n + (1 - \gamma) \Delta t\, A_n, \qquad
   V_{n+1} = V^* + \gamma \Delta t\, A_{n+1},

:math:`G` (all the terms but the inertia, a damping taken at the predicted
velocity :math:`V^*`) is only evaluated, never solved: no Newton iteration,
also for a nonlinear model. At each time step, the script sets the explicit
variables at the new time (``explicit_predict_<model>()``), solves the other
variables of the model, implicit, with them given (as a partial step: a
temperature with the displacement at :math:`t_{n+1}`; their velocity
``Dot_u`` meanwhile :math:`V_n + \Delta t\, A_n`, their acceleration
:math:`A_n`), then
(``explicit_solve_<model>()``) assembles the residual with the inertia set
to zero, all the variables at :math:`t_{n+1}`, and solves the system of the
mass matrix :math:`M` alone (that of the
inertia term, assembled once: the density must not change with the time or
the unknowns), on the free dofs. The mass is **consistent** (factorized
once, ``"mass": "consistent"``, the default) or **lumped** (``"lumped"``:
diagonal, the sums of its rows; a larger stable time step, for P1 or Q1
elements: with P2 on simplices, some sums are not positive and the script
says so). On the dofs of a Dirichlet condition, the displacement is the
imposed value at :math:`t_{n+1}`, the velocity and acceleration its time
derivatives (central differences of its expression). An explicit
displacement coupled with an implicit temperature (thermoelasticity) gives
the same result in one model or in two (the temperature solved first).

The **explicit generalized-**:math:`\alpha` scheme (Hulbert and Chung,
1996) adds a numerical damping of the high frequencies, as HHT and the
generalized-:math:`\alpha` scheme do for the implicit ones (HHT itself
weights the stiffness at the new time: it is implicit),

.. math::

   M \big((1 - \alpha_m) A_{n+1} + \alpha_m A_n\big) &= -G(U_n, V_n, t_n), \\
   U_{n+1} &= U_n + \Delta t V_n + \Delta t^2 \big((\tfrac12 - \beta)
   A_n + \beta A_{n+1}\big), \\
   V_{n+1} &= V_n + \Delta t \big((1 - \gamma) A_n + \gamma A_{n+1}\big),

with :math:`\alpha_m = (2\rho_b - 1)/(1 + \rho_b)`, :math:`\beta = (5 -
3\rho_b)/((1 + \rho_b)^2(2 - \rho_b))`, :math:`\gamma = 3/2 - \alpha_m`.
It is written with the same steps: the **memory** :math:`\tilde A_n =
-M^{-1} G(U_n, V_n, t_n)`, solved at the end of the previous step with all
the variables at :math:`t_n` (``u__mem``), gives :math:`A_{n+1}`, then
:math:`U_{n+1}` and :math:`V_{n+1}`, all known before the step; the
implicit variables are solved with them given; then the memory of the
next step. ``Dot2_u`` in the outputs is the memory, the acceleration at the
saved time (second order; the acceleration :math:`A_{n+1}` of the scheme is
only first order).

An explicit scheme is stable if :math:`\Delta t\, \omega_{max} \le
\Omega`: :math:`1/\sqrt{\gamma/2}` for Newmark (2 for the central
difference); for the explicit generalized-:math:`\alpha` scheme, the largest
:math:`\Omega` where the spectral radius of its amplification matrix is at
most 1 (2 for :math:`\rho_b = 1`, 1.98 for 0.8, 1.77 for 0.3247),
:math:`\omega_{max}^2`
the largest eigenvalue of :math:`M^{-1}K` (about the wave speed over the
size of the elements). The script estimates it at the start (power
iterations), reports the stable time step (``stable_time_step``), stops
with an error giving the number of time steps needed if the time step is
larger, and warns when it is close. A Dirichlet condition of an explicit
variable is by simplification (or by penalization, which stiffens: a much
smaller stable time step), not by a multiplier nor on a normal component.

.. _lab-runge-kutta:

**The explicit Runge-Kutta schemes** (``rk2``: Heun's, the explicit
trapezoidal rule; ``rk4``: the classical one) integrate :math:`M \dot U =
-G(U, t)` at first order, :math:`\dot U = V`, :math:`M \dot V = -G(U, V,
t)` at second order (:math:`G`: all the terms but the time derivative,
the damping included), stage by stage from their Butcher tableau: each
stage sets the variables (and velocities) at its time :math:`t_n + c_i
\Delta t`, solves the other variables of the model, which must be
stationary (a displacement quasi-static with an RK temperature), and solves
the system of the mass matrix for the derivatives, as the explicit schemes
above (consistent or lumped mass, the Dirichlet values and their
derivatives on their dofs; the conditions by simplification or
penalization). The variables in time of a model of an RK scheme all have
the same one (a wave and a diffusion coupled in one model: both RK4), and
the model is solved as a whole (not by partial steps). The first stage is
the derivative at the start of the step, kept from the end of the previous
one: an RK2 step costs two evaluations, an RK4 step four (each one an
assembly, the solve of the other variables, the mass systems).
``runge_kutta_step_<model>()`` and ``runge_kutta_rates_<model>(t)`` in the
script. The stability limit of the time step is :math:`\Delta t\,
\lambda_{max} \le 2` (RK2) or 2.785 (RK4) at first order, :math:`\lambda_{max}` the
largest eigenvalue of :math:`M^{-1}K` (a diffusion: it grows as
:math:`1/h^2`, the explicit schemes suit slow diffusions or small meshes),
:math:`\Delta t\, \omega_{max} \le 2\sqrt{2}` (RK4) at second order; it is
estimated and checked at the start as above. In the outputs, ``Dot_u`` and
``Dot2_u`` are the derivatives at the saved time (from the equation).

**The implementation.** The scheme is written in the script with GWFL macros
and data of the model, updated by the time loop (they can be read in the
exported script):

- ``T__prev``, ``T__rate`` and, for BDF2, ``T__prev2`` (data on the finite
  element method of ``T``): :math:`U_n`, :math:`\dot U_n`, :math:`U_{n-1}`;
  ``T__scheme``: the coefficients :math:`(c_0, c_1, c_2, c_3)` of the
  current step.
- Second order: ``u__prev``, ``u__rate``, ``u__rate2`` and, for HHT and
  generalized-:math:`\alpha`, ``u__mem`` (:math:`U_n, V_n, A_n, m_n`); the
  macros ``Dot2_u`` (``u__acc(1)*(u - u__prev)/sqr(timestep) +
  u__acc(2)*u__rate/timestep + u__acc(3)*u__rate2``), ``Dot_u`` (with
  ``u__vel``) and ``u__inertia`` (:math:`\tilde A`, with ``u__inertia_c``;
  ``Dot2_u`` for Newmark), ``Previous_Dot2_u``; the inertia term
  ``rho*u__inertia.Test_u``, the damping ones ``alpha_M*rho*Dot_u.Test_u``
  and ``beta_K*(lambda_L*Trace(Sym(Grad(Dot_u)))*Id(meshdim) +
  2*mu_L*Sym(Grad(Dot_u))):Grad_Test_u``.
- The macros ``Previous_T`` (``T__prev``), ``Previous_Dot_T`` (``T__rate``)
  and ``Dot_T``: ``(T__scheme(1)*T + T__scheme(2)*T__prev +
  T__scheme(3)*T__prev2)/timestep + T__scheme(4)*T__rate``. The time
  derivative term of the module, ``rho*cp*Dot_T*Test_T``, is then an
  ordinary term (linear: assembled with the others, again when the
  coefficients change).
- The time ``t`` and the time step ``timestep`` of the expressions are those
  of the ``gf.Model`` (``set_time``, ``set_time_step``: data of the model, so
  that the terms using them are assembled again when they change); the
  imposed values that depend on the time (Dirichlet data) are interpolated
  again at each step.
- The loop: ``set_time(t, dt)`` (the time, the time step, the data depending
  on the time), the models solved (in turn, or by staggered iterations),
  then ``shift(k)``: ``T__rate`` gets the interpolation of ``Dot_T``,
  ``T__prev2`` the value of ``T__prev``, ``T__prev`` the value of ``T``, and
  after the first step the coefficients of the scheme from then on (BDF2);
  second order, ``u__rate``, ``u__rate2``, ``u__mem`` get the
  interpolations of ``Dot_u``, ``Dot2_u``, ``u__inertia``, then
  ``u__prev`` the value of ``u``;
  ``save(k, t)`` every ``save.every`` steps and at the end (the
  post-processing of each model, its VTU file, its scalar results appended
  to its series).

A new scheme is thus new coefficients (or a new expression of ``Dot_u``,
``Dot2_u``), its history and its update after each step
(``scheme_coefficients`` and ``second_order_coefficients`` in
``model.py``, ``time_declarations`` and the time loop in ``codegen.py``);
the modules do not change.

.. _lab-modal:

Modal analysis
--------------

A ``modal`` global solver computes the **eigenmodes** of one model::

  {"name": "modes", "type": "modal", "steps": ["fork"], "modes": 6, "shift": 0}

They are the solutions of

.. math::

   K \varphi = \lambda M \varphi,

where :math:`K` is the tangent matrix of the model (at the initial values
of its variables, or at the state left by the solver before it,
``"start": "previous"``: a prestressed structure, a nonlinear model at its
equilibrium) and :math:`M` the matrix of its time derivatives (the inertia
term of its modules, :math:`\partial u/\partial t` replaced by :math:`u`:
:math:`\int \rho\, u\cdot v` for the elasticity, :math:`\int \rho c_p T
v` for the heat, :math:`m` and :math:`d` for a PDE of order 2 and 1). The
transient properties of the modules (``rho``, ``cp``, ``m``) are then
required, the damping (``alpha_M``, ``beta_K``, ``d`` at order 2) is
ignored. The eigenproblem is of the highest order of the time derivatives
of the variables of the model; the variables of a lower order (a
temperature with a displacement) are quasi-static, without mass:

- second order (the elastodynamics, a PDE of order 2):
  :math:`\lambda = \omega^2`, the results give the frequencies
  :math:`f = \omega/2\pi` (``frequencies``, Hz) and, for a displacement,
  the **effective mass** of each mode along each axis,
  :math:`(\varphi^T M r)^2` with :math:`\varphi` normalized by
  :math:`\varphi^T M \varphi = 1` and :math:`r` the unit translation
  (``effective_mass``; ``mass`` is :math:`r^T M r`, the mass that moves: their
  ratio is the share of the mass excited by a motion of the supports along
  that axis, its sum over the modes tends to 1);
- first order (the heat, a PDE of order 1): :math:`\lambda` is a decay
  rate (1/s), a mode decreasing as :math:`e^{-\lambda t}`; the results give
  the ``time_constants`` :math:`1/\lambda`.

The ``modes`` eigenvalues nearest to the **shift** are computed (a
frequency in Hz at second order, a rate at first order; 0, the default: the
lowest ones). The dofs of the Dirichlet conditions by simplification are
removed (the modes are zero there); the multipliers have no mass (their
eigenvalues are infinite, never found). The eigenvalues are computed by
ARPACK through SciPy (``scipy.sparse.linalg.eigsh``, or ``eigs`` for a
nonsymmetric matrix) in shift-invert mode: the matrix :math:`K - \sigma M`
is factorized once (SuperLU) and the largest eigenvalues of :math:`(K -
\sigma M)^{-1} M` are those nearest to :math:`\sigma`. With a shift 0,
:math:`\sigma` is taken slightly negative, so that a free body, whose rigid
modes are at 0, can be factorized. A small system is solved dense (LAPACK).

Each mode is written to a VTU file (``fork_mode001.vtu``...), post-processed
as a solution (its von Mises stress...), scaled to a largest value 1 of its
variables with a time derivative (the sign: its largest component
positive). In the window, the results are a series of the modes: the slider
of the view goes from one to the other, the *Results* node shows the table
of the modes (frequency, effective masses in % of the mass) and the curves
by mode. The values of the variables are restored after the computation
(the solver after it starts from the same state).

When the ``getfem`` module has an eigensolver, ``gf.eigsh(K, M, nev,
sigma)`` (that of getfem-rs: ARPACK-ng, the shifted matrix factorized by
MUMPS; the same arguments as SciPy's), it is used for a symmetric problem;
the results name the eigensolver used (``eigensolver``). See
``examples/tuning_fork.gflab``.

Outputs
-------

An output is an integral of a GWFL expression on a selection (a heat flow,
a reaction force, an area); its value is given in *Messages* and in the
table of the *Results* node. The variables, the exported fields of the
modules (the heat flux, the von Mises stress) and the fields are written to
a |vtu| file per model.
