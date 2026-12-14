# Images of the home page and of the tutorials, rendered with VTK:
# - a plate heated by Joule effect, after
#   interface/tests/python/demo_thermo_elasticity_electrical_coupling.py
#   (colour: temperature; white lines: electric current; displacement
#   amplified), on the home page (1200x900, with a lower heat transfer
#   coefficient so that the hot zones spread) and for the first tutorial
#   (1200x340, shown at half size);
# - the wheel in contact of interface/tests/python/demo_wheel_contact.py
#   (colour: Von Mises stress), for the second tutorial (800x800, shown at
#   half size).
# Usage (from doc/sphinx): python3 make_images.py  (needs getfem and vtk)
import os
import numpy as np
import getfem as gf
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

SOURCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'source')

# Plate heated by Joule effect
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


def surface(mesh, mfu, U, scale, mff, field):
    """Face of a deformed 2D body, coloured by a scalar field, as polydata."""
    sl = gf.Slice(('none',), mesh, 4)
    X = sl.pts() + scale*gf.compute_interpolate_on(mfu, U, sl)
    f = gf.compute_interpolate_on(mff, field, sl)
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
    top.GetPointData().AddArray(vtk_array(f, 'f'))
    top.GetPointData().SetNormals(vtk_array(np.tile([0., 0., 1.], (n, 1)), 'N'))
    return top


def slab(top, fmin, fmax, depth):
    """Actors of a face and of its walls (extruded by depth), coloured from
    the navy and teal of the site to a glowing yellow."""
    lut = vtk.vtkColorTransferFunction()
    for s, c in ((0.0, '#16324f'), (0.25, '#1f6f78'), (0.5, '#c8553d'),
                 (0.75, '#f2a541'), (1.0, '#fff1c1')):
        lut.AddRGBPoint(fmin + s*(fmax - fmin),
                        *[int(c[i:i+2], 16)/255. for i in (1, 3, 5)])
    ext = vtk.vtkLinearExtrusionFilter()
    ext.SetInputData(top)
    ext.SetExtrusionTypeToVectorExtrusion()
    ext.SetVector(0, 0, -depth)
    walls = vtk.vtkPolyDataNormals()
    walls.SetInputConnection(ext.GetOutputPort())
    walls.SetFeatureAngle(40)
    actors = []
    for mapper in (vtk.vtkPolyDataMapper(), vtk.vtkPolyDataMapper()):
        mapper.SetLookupTable(lut)
        mapper.SetScalarModeToUsePointFieldData()
        mapper.SelectColorArray('f')
        mapper.SetUseLookupTableScalarRange(True)
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        prop.SetAmbient(0.3); prop.SetDiffuse(0.75)
        prop.SetSpecular(0.2); prop.SetSpecularPower(30)
        actors.append(actor)
    actors[0].GetMapper().SetInputData(top)
    actors[1].GetMapper().SetInputConnection(walls.GetOutputPort())
    return actors


def current_lines(top):
    """Actor of the current lines of the plate, from its left edge."""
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
    return lines


def render(actors, out, size, focal, position, zoom, up=(0, 0, 1)):
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    for actor in actors:
        ren.AddActor(actor)
    ren.UseFXAAOn()
    cam = ren.GetActiveCamera()
    cam.SetFocalPoint(*focal)
    cam.SetPosition(*position)
    cam.SetViewUp(*up)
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



def plate(D):
    md = solve(D)
    T = md.variable('T')
    top = surface(mesh, mfu, md.variable('u'), 3./np.abs(md.variable('u')).max(),
                  mft, T)
    J = md.interpolation('-t/rho*Grad(V)', mfu)
    sl = gf.Slice(('none',), mesh, 4)
    J = gf.compute_interpolate_on(mfu, J, sl)
    top.GetPointData().SetVectors(
        vtk_array(np.vstack([J, np.zeros(J.shape[1])]).T, 'J'))
    return slab(top, T.min(), T.max(), 2.5) + [current_lines(top)]


render(plate(0.15), os.path.join('.static', 'coupled_plate.png'),
       (1200, 900), (50, 12.5, -1), (10, -45, 75), 1.3)
render(plate(10.), os.path.join('tutorial', 'images', 'thumb_thermo.png'),
       (1200, 340), (50, 12.5, -1), (50, -30, 110), 3.1)


# Wheel in contact with a deformable foundation
def wheel():
    E, nu, force = 21E6, 0.3, 1E7
    cmu = E/(2*(1+nu))
    clambdastar = 2*cmu*nu/(1-nu)          # plane stress
    wheel = gf.Mesh('generate', gf.MesherObject(
        'set minus', gf.MesherObject('ball', [0., 15.], 15.),
        gf.MesherObject('ball', [0., 15.], 8.)), 1., 2)
    ground = gf.Mesh('import', 'structured',
                     'GT="GT_PK(2,1)";SIZES=[30,10];NOISED=0;NSUBDIV=[31,11];')
    ground.translate([-15., -10.])
    HOLE, CONTACT, BOTTOM = 1, 2, 3
    wheel.set_region(HOLE, wheel.outer_faces_in_box([-8.1, 6.9], [8.1, 23.1]))
    wheel.set_region(CONTACT, wheel.outer_faces_with_direction([0., -1.],
                                                              np.pi/4.5))
    wheel.region_subtract(CONTACT, HOLE)
    ground.set_region(BOTTOM, ground.outer_faces_with_direction([0., -1.], 0.01))

    mfu1 = gf.MeshFem(wheel, 2); mfu1.set_classical_fem(2)
    mfu2 = gf.MeshFem(ground, 2); mfu2.set_classical_fem(2)
    mfl = gf.MeshFem(wheel, 2); mfl.set_classical_fem(1)
    mflc = gf.MeshFem(wheel, 1); mflc.set_classical_fem(1)
    mfvm1 = gf.MeshFem(wheel, 1); mfvm1.set_classical_discontinuous_fem(2)
    mfvm2 = gf.MeshFem(ground, 1); mfvm2.set_classical_discontinuous_fem(2)
    mim1 = gf.MeshIm(wheel, 4)
    mim1c = gf.MeshIm(wheel, gf.Integ('IM_STRUCTURED_COMPOSITE(IM_TRIANGLE(4),2)'))
    mim2 = gf.MeshIm(ground, 4)

    md = gf.Model('real')
    md.add_fem_variable('u1', mfu1)
    md.add_fem_variable('u2', mfu2)
    md.add_initialized_data('cmu', [cmu])
    md.add_initialized_data('clambdastar', [clambdastar])
    md.add_isotropic_linearized_elasticity_brick(mim1, 'u1', 'clambdastar', 'cmu')
    md.add_isotropic_linearized_elasticity_brick(mim2, 'u2', 'clambdastar', 'cmu')
    md.add_Dirichlet_condition_with_multipliers(mim2, 'u2', 1, BOTTOM)
    md.add_initialized_data('gamma0', [1./E])
    md.add_interpolate_transformation_from_expression('Proj1', wheel, ground,
                                                      '[X(1);0]')
    md.add_filtered_fem_variable('lambda1', mflc, CONTACT)
    md.add_nonlinear_term(mim1c, 'lambda1*(Test_u1.[0;1])'
                          '-lambda1*(Interpolate(Test_u2,Proj1).[0;1])', CONTACT)
    md.add_nonlinear_term(mim1c, '-(gamma0*element_size)*(lambda1 + neg_part('
                          'lambda1+(1/(gamma0*element_size))*((u1-Interpolate('
                          'u2,Proj1)+X-Interpolate(X,Proj1)).[0;1])))'
                          '*Test_lambda1', CONTACT)
    md.add_filtered_fem_variable('lambda_D', mfl, HOLE)
    md.add_initialized_data('F', [force/(8*2*np.pi)])
    md.add_variable('alpha_D', 1)
    md.add_linear_term(mim1, '-lambda_D.Test_u1 + (alpha_D*[0;1] - u1)'
                       '.Test_lambda_D + (lambda_D.[0;1] + F)*Test_alpha_D'
                       ' + 1E-6*alpha_D*Test_alpha_D', HOLE)
    md.solve('rtol', 1E-9, 'max_iter', 40)

    VM1 = md.compute_isotropic_linearized_Von_Mises_or_Tresca(
        'u1', 'clambdastar', 'cmu', mfvm1)
    VM2 = md.compute_isotropic_linearized_Von_Mises_or_Tresca(
        'u2', 'clambdastar', 'cmu', mfvm2)
    vmax = max(VM1.max(), VM2.max())
    return (slab(surface(wheel, mfu1, md.variable('u1'), 1., mfvm1, VM1),
                 0., vmax, 4.) +
            slab(surface(ground, mfu2, md.variable('u2'), 1., mfvm2, VM2),
                 0., vmax, 4.))


render(wheel(), os.path.join('tutorial', 'images', 'thumb_wheel.png'),
       (800, 800), (0, 8, -2), (-22, 26, 50), 1.1, up=(0, 1, 0))
