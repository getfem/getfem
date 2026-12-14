# Images of a plate heated by Joule effect, after
# interface/tests/python/demo_thermo_elasticity_electrical_coupling.py:
# - the image of the home page (1200x900), with a lower heat transfer
#   coefficient so that the hot zones spread;
# - the thumbnail of the first tutorial (1200x340, shown at half size), seen
#   from above, with the coefficient of the demo.
# Colour: temperature; white lines: electric current; displacement amplified.
# Usage (from doc/sphinx): python3 make_home_image.py  (needs getfem and vtk)
import os
import numpy as np
import getfem as gf
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

SOURCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'source')

# Model of the demo
t, E, nu, F = 1., 21E6, 0.3, 100E2
kappa, air_temp = 4., 20.
alpha_th, T0, rho_0, alpha = 16.6E-6, 20., 1.754E-8, 0.0039
h, k = 1.5, 2

holes = [gf.MesherObject('ball', [x, 12.5], 8.) for x in (25., 50., 75.)]
mo = gf.MesherObject('set minus',
                     gf.MesherObject('rectangle', [0., 0.], [100., 25.]),
                     gf.MesherObject('union', *holes))
gf.util('trace level', 0)
mesh = gf.Mesh('generate', mo, h, 2)

RIGHT, LEFT, TOP, BOTTOM, HOLES = 1, 2, 3, 4, 5
mesh.set_region(HOLES, mesh.outer_faces_in_box([1., 1.], [99., 24.]))
for rg, d in ((RIGHT, [1., 0.]), (LEFT, [-1., 0.]),
              (TOP, [0., 1.]), (BOTTOM, [0., -1.])):
    mesh.set_region(rg, mesh.outer_faces_with_direction(d, 0.01))
    mesh.region_subtract(rg, HOLES)

mfu = gf.MeshFem(mesh, 2); mfu.set_classical_fem(k)
mft = gf.MeshFem(mesh, 1); mft.set_classical_fem(k)
mim = gf.MeshIm(mesh, 2*k)


def solve(D):
    """The coupled problem, D: heat transfer coefficient (10 in the demo)."""
    md = gf.Model('real')
    md.add_fem_variable('u', mfu)
    md.add_fem_variable('T', mft)
    md.add_fem_variable('V', mft)
    for name, val in (('t', t), ('E', E), ('nu', nu), ('alpha_th', alpha_th),
                      ('T0', T0), ('F', F), ('rho_0', rho_0), ('alpha', alpha),
                      ('kappaT', kappa), ('D', D), ('T_air', air_temp),
                      ('V0', 0.1)):
        md.add_initialized_data(name, val)
    md.add_macro('sigma', 'E/(1+nu)*( nu/(1-nu)*(Div(u)-2*alpha_th*T)*Id(2)'
                          '+(Sym(Grad(u))-alpha_th*T*Id(2)) )')
    md.add_macro('rho', 'rho_0*(1+alpha*(T-T0))')
    md.add_linear_term(mim, 't*sigma:Grad(Test_u)')
    md.add_Dirichlet_condition_with_multipliers(mim, 'u', k-1, LEFT)
    md.add_linear_term(mim, '-t*F*Test_u(1)', RIGHT)
    md.add_nonlinear_term(mim, 't/rho*Grad(V).Grad(Test_V)')
    md.add_Dirichlet_condition_with_multipliers(mim, 'V', k-1, RIGHT)
    md.add_Dirichlet_condition_with_multipliers(mim, 'V', k-1, LEFT, 'V0')
    md.add_linear_term(mim, 't*kappaT*Grad(T).Grad(Test_T)'
                            ' + 2*D*(T-T_air)*Test_T')
    md.add_linear_term(mim, 't*D*(T-T_air)*Test_T', TOP)
    md.add_linear_term(mim, 't*D*(T-T_air)*Test_T', BOTTOM)
    md.add_nonlinear_term(mim, '-t/rho*Norm_sqr(Grad(V))*Test_T')
    md.solve('rtol', 1E-9, 'max_iter', 100)
    return md


def vtk_array(a, name):
    va = numpy_to_vtk(np.ascontiguousarray(a), deep=True)
    va.SetName(name)
    return va


def plate(md):
    """Top face of the deformed plate (3 cm at most), with T and current J."""
    sl = gf.Slice(('none',), mesh, 4)
    U = gf.compute_interpolate_on(mfu, md.variable('u'), sl)
    T = gf.compute_interpolate_on(mft, md.variable('T'), sl)
    J = gf.compute_interpolate_on(
        mfu, md.interpolation('-t/rho*Grad(V)', mfu), sl)
    X = sl.pts() + 3./np.abs(U).max()*U
    tri = sl.splxs(2)[0]
    n = X.shape[1]
    top = vtk.vtkPolyData()
    points = vtk.vtkPoints()
    points.SetData(vtk_array(np.vstack([X, np.zeros(n)]).T, 'points'))
    top.SetPoints(points)
    cells = vtk.vtkCellArray()
    cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0, tri.size+1, 3), deep=True),
                  numpy_to_vtkIdTypeArray(tri.T.ravel().astype(np.int64),
                                          deep=True))
    top.SetPolys(cells)
    top.GetPointData().AddArray(vtk_array(T, 'T'))
    top.GetPointData().SetVectors(vtk_array(np.vstack([J, np.zeros(n)]).T, 'J'))
    top.GetPointData().SetNormals(vtk_array(np.tile([0., 0., 1.], (n, 1)), 'N'))
    return top, T.min(), T.max()


def render(md, out, size, position, zoom):
    top, tmin, tmax = plate(md)

    # Walls of the plate, thickness exaggerated
    ext = vtk.vtkLinearExtrusionFilter()
    ext.SetInputData(top)
    ext.SetExtrusionTypeToVectorExtrusion()
    ext.SetVector(0, 0, -2.5)
    walls = vtk.vtkPolyDataNormals()
    walls.SetInputConnection(ext.GetOutputPort())
    walls.SetFeatureAngle(40)

    # Temperature colours: from the navy and teal of the site to a glowing yellow
    lut = vtk.vtkColorTransferFunction()
    for s, c in ((0.0, '#16324f'), (0.25, '#1f6f78'), (0.5, '#c8553d'),
                 (0.75, '#f2a541'), (1.0, '#fff1c1')):
        lut.AddRGBPoint(tmin + s*(tmax - tmin),
                        *[int(c[i:i+2], 16)/255. for i in (1, 3, 5)])

    def coloured(mapper):
        mapper.SetLookupTable(lut)
        mapper.SetScalarModeToUsePointFieldData()
        mapper.SelectColorArray('T')
        mapper.SetUseLookupTableScalarRange(True)
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        prop.SetAmbient(0.3); prop.SetDiffuse(0.75)
        prop.SetSpecular(0.2); prop.SetSpecularPower(30)
        return actor

    top_mapper = vtk.vtkPolyDataMapper(); top_mapper.SetInputData(top)
    walls_mapper = vtk.vtkPolyDataMapper()
    walls_mapper.SetInputConnection(walls.GetOutputPort())

    # Current lines from the left edge, just above the plate
    seeds = vtk.vtkLineSource()
    seeds.SetPoint1(0.3, 0.6, 0); seeds.SetPoint2(0.3, 24.4, 0)
    seeds.SetResolution(16)
    tracer = vtk.vtkStreamTracer()
    tracer.SetInputData(top)
    tracer.SetSourceConnection(seeds.GetOutputPort())
    tracer.SetIntegratorTypeToRungeKutta45()
    tracer.SetIntegrationDirectionToForward()
    tracer.SetMaximumPropagation(400)
    tracer.SetSurfaceStreamlines(True)
    lift = vtk.vtkTransform(); lift.Translate(0, 0, 0.05)
    lifted = vtk.vtkTransformFilter()
    lifted.SetInputConnection(tracer.GetOutputPort()); lifted.SetTransform(lift)
    tube = vtk.vtkTubeFilter()
    tube.SetInputConnection(lifted.GetOutputPort())
    tube.SetRadius(0.09); tube.SetNumberOfSides(8)
    lines_mapper = vtk.vtkPolyDataMapper()
    lines_mapper.SetInputConnection(tube.GetOutputPort())
    lines_mapper.ScalarVisibilityOff()
    lines = vtk.vtkActor(); lines.SetMapper(lines_mapper)
    lines.GetProperty().SetColor(1, 1, 1)
    lines.GetProperty().SetOpacity(0.45)

    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    for actor in (coloured(top_mapper), coloured(walls_mapper), lines):
        ren.AddActor(actor)
    ren.UseFXAAOn()
    cam = ren.GetActiveCamera()
    cam.SetFocalPoint(50, 12.5, -1)
    cam.SetPosition(*position)
    cam.SetViewUp(0, 0, 1)
    ren.ResetCamera()
    cam.Zoom(zoom)

    win = vtk.vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.AddRenderer(ren)
    win.SetSize(*size)
    win.SetMultiSamples(0)  # FXAA instead: multisampling gives a black image off screen
    win.Render()
    image = vtk.vtkWindowToImageFilter()
    image.SetInput(win); image.ReadFrontBufferOff()
    writer = vtk.vtkPNGWriter()
    writer.SetFileName(os.path.join(SOURCE, out))
    writer.SetInputConnection(image.GetOutputPort())
    writer.Write()


render(solve(0.15), os.path.join('.static', 'coupled_plate.png'),
       (1200, 900), (10, -45, 75), 1.3)
render(solve(10.), os.path.join('tutorial', 'images', 'thumb_thermo.png'),
       (1200, 340), (50, -30, 110), 3.1)
