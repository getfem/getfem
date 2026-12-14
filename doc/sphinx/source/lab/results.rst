.. include:: ../replaces.txt

.. _lab-results:

Results
========

.. image:: images/results.png
   :width: 100%
   :alt: The von Mises stress of a plate with a hole, on the deformed shape

After a solve, the *Results* node lists the models, then their fields; its
form shows a table of the results (the outputs of the models). With a
result field selected, its form sets:

* the component (or the magnitude) of a vector field;
* the deformed shape, with its scale factor (displacements);
* the colormap and the color range (empty bounds: the range of the values);
* isolines, evenly spaced in the range, and color bands;
* the edges of the elements over the field (*mesh edges*, also the **Edges**
  button of the view);
* the coordinate axes around the field, graduated (*axes*);
* the font size of the labels of the color bar (*Font size*, 12 pt by
  default), the title and the axes in proportion;
* arrows of a vector field, on a regular grid, of a length proportional to
  the magnitude;
* a cut line (2D);
* a section plane (3D, see below);
* **layers** drawn over the field, as many as wanted (*Add arrows*, *Add
  isolines*; × removes one): arrows of a vector field (their number along
  the longest side, their length), isolines of any field (a component or the
  magnitude of a vector, the number of levels evenly spaced in its range; on
  the boundary in 3D), each in its color (black, white, gray, red, blue,
  green, magenta). The temperature of ``busbar_joule.gflab``, for instance,
  is shown with the arrows of the current density and the equipotentials
  (the isolines of ``V``) around the hole. In the file, a graphic has
  ``"layers": [{"type": "arrows", "field": "current_density", "count": 25,
  "scale": 1.5, "color": "black"}, {"type": "isolines", "field": "V",
  "component": null, "count": 12, "color": "white"}]``.

A click on a 2D field shows its value under the toolbar of the view. The
**Cut line** tool draws a segment A → B (it can also be typed in the form):
the field is plotted along it under the view (with gaps outside the
domain), and the values can be saved as a CSV file.

A 3D field can be cut by a **section plane**, set in the **Section** bar
under the view: *clip* shows the part behind the plane (the normal points
to the part removed), the values on the cut face; *slice* shows the
section only, in the faint surface of the whole shape, or several parallel
slices (their number next to the mode), evenly spaced across the field,
the middle one through the plane. With *Edges*, the edges of the
elements are drawn on the section: where the plane cuts their faces (and
their edges on the boundary kept by a clip). **X**, **Y**, **Z**
turn the plane normal to an axis, **Invert** keeps the other side, the
slider moves the plane along its normal, and a point of the plane and its
normal can be typed. With **Plane** on, the plane is also shown in the
view and moved with the mouse: dragged along its normal (the plane or the
shaft of its arrow), turned (the tip of the arrow); the section is
computed when the button is released. The plane is in the undeformed
configuration (the part cut is then deformed); in the file,
``"section": {"mode": "clip", "origin": [0, 0, 0.5], "normal": [0, 0, 1]}``.

These settings are saved in the model file, in the graphics of the model
(``graphics``: one per result field by default, named after it). Being
display settings only, the graphics are shown in the *Results*, next to the
fields: *Add a graphic* (right click on a model, on its node in the results
or on a field) gives another view of a field, with bands or its own cut
line, say. Added before a computation, a graphic is shown grayed until the
results have its field. The graphics come back when the file is reopened,
and changing them does not make the results out of date.

Results in time (a ``transient`` solver, see :ref:`lab-models`) show the
last saved time first; a **time bar** under the view chooses another one
(the slider, or *Play*: one after the other), for every field and graphic.
The table of the *Results* node then gives the values at that time, and
*In time* plots a scalar result (an output, an extremum) against the time.

Graphics of expressions
^^^^^^^^^^^^^^^^^^^^^^^

The field of a graphic may also be a GWFL **expression** of the variables and
of the macros of the model (its *Expression*, under its field): ``Grad_u``,
``Norm(Grad_T)``, ``sigma(1,1)`` (a component of the stress), ``Dot_T``...;
the field it computes is named by the expression (in the legend, in the
lists of fields). The *Field* of the graphic is kept: it is shown again when
the expression is emptied, and choosing a field replaces the expression.
It is computed from the results, without solving again: at each saved time
(with each |vtu| file, and at the times of the scalar results), the solve
saves the **state** of the model (its time, its variables and the data of
their time schemes, in a ``.npz`` file), and
writes a second script, ``post_getfem.py``, which declares the models as the
solve script does, but does not solve them; it sets each saved state and
interpolates the expressions, on discontinuous elements of a degree less
than the variables (a gradient is discontinuous between the elements), in a
``.post.vtu`` file next to the |vtu| file. This runs in a separate process,
in a few seconds, as soon as an expression is given or changed, and after
each solve, for every saved time; the field is then shown as any other one
(a vector one: its magnitude, its components, arrows), and is available to
the layers of the other graphics. Changing an expression does not make the
results out of date; an expression GWFL does not accept is reported (the
graphic then has no field). The integrated quantities and the plots are
computed again so too (see :ref:`lab-plots`). Results of a version of the
Lab without saved states have to be computed again.

.. _lab-plots:

Plots
^^^^^

A model may have **plots** (*Add a plot* on the model or on its node in the
*Results*, then *Add a curve*), shown in the *Results* with its fields and
its graphics (grayed while not computed): 1D graphs of curves computed with the solution, each curve a scalar
GWFL expression (a variable, a macro of the modules, ``von_mises``,
``Norm(J_field)``, ``u(2)``, ``T - 20``, its gradient...). The abscissa of a
plot is

* **along a line**: each curve along a segment from A to B (its *Number of
  points*, 101 by default), against the distance from A; outside the domain
  (a hole, the segment going out) the curve has a gap. In time, its *Times*
  are ``last`` (the end, the default), ``all`` (each saved time) or a list of
  times (``10, 20, 60``: the nearest saved ones), a curve each (labeled with
  its time);
* **in time**: each curve the value at a point, the integral or the average
  of the expression on a selection, at each saved time (a stationary solver:
  one value).

The curves are computed by the script at each saved time (the GWFL
expression interpolated at the points of the mesh with
``md.interpolation(expr, points, mesh)``), and stored in the results
(``plots`` of the model in ``results.json``). A plot or an integrated
quantity added or changed after the solve is computed again from the saved
states (see above), at every saved time, without solving again; the results
stay up to date. Selecting a plot (*profile (plot along a line)*) shows it
in place of the view, its curves of different colors with their legend (in
the corner the curves leave free), its form being that of the plot (its
curves are its nodes); **CSV…** saves the values of the curves (curve, abscissa,
value; empty outside the domain). The examples ``plate_heating.gflab`` (the
temperature across the plate at four times, and in time at three places) and
``busbar_joule.gflab`` (the temperature along the axis, interrupted by the
hole, and along the edge; the current density across the bar) have plots.

The fields are also in the |vtu| files of the working folder, to be opened
with ParaView, for instance; in time, one per saved time, gathered by a
``.pvd`` collection (the fields of the expressions: in the ``.post.vtu``
files).

Exporting the view
^^^^^^^^^^^^^^^^^^

**File → Export the view...** (or the **Export** button of the view) writes
what the view shows (a field, a mesh, a geometry). A dialog asks first for
the format (PNG by default), for an image or vector graphics, and for the
pixel density of an image (with the size in pixels it gives), then for the
file:

- *image* (PNG, JPEG, TIFF, or a PDF, SVG or EPS holding the image; the
  default, a PDF included), at the pixel density chosen (300 dpi by
  default, a pixel of the view counting for 1/96 inch), the page of a PDF
  having the size of the view. PNG is lossless and keeps the edges and the
  lines sharp; JPEG gives smaller files of photographs rather;
- *vector* (PDF if asked, SVG, EPS, PostScript: their default), for the
  exceptions where a document needs it: the view drawn again by matplotlib.
  A 2D view in its plane (the field with smooth colors, the edges, the
  isolines, the color bar and the title); a 3D view as seen by its camera,
  the faces shaded and sorted from the farthest (painter's algorithm), the
  faces turned away and the hidden edges left out, on a white background,
  with the color bar and the title.

The choices are kept for the next export.
