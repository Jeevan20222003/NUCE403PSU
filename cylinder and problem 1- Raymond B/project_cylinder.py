import matplotlib.pyplot as plt
import openmc
import numpy as numpy

openmc.config['cross_sections'] = '/home/rayjbryant/Desktop/Penn State Nuclear Engineering MEng/Spring 2026/NUCE 408/Project/Project Codebase/Main/src/endfb-viii.1-hdf5/cross_sections.xml'

#Spent Fuel Materials

u234 = openmc.Nuclide('U234')
u235 = openmc.Nuclide('U235')
u236 = openmc.Nuclide('U236')
u238 = openmc.Nuclide('U238')
np237 = openmc.Nuclide('NP237')
pu238 = openmc.Nuclide('PU238')
pu239 = openmc.Nuclide('PU239')
pu240 = openmc.Nuclide('PU240')
pu241 = openmc.Nuclide('PU241')
pu242 = openmc.Nuclide('PU242')
am241 = openmc.Nuclide('AM241')
cm244 = openmc.Nuclide('CM244')
sr90 = openmc.Nuclide('SR90')
cs134 = openmc.Nuclide('CS134')
cs137 = openmc.Nuclide('CS137')
ba137 = openmc.Nuclide('BA137')
ce144 = openmc.Nuclide('CE144')
eu154 = openmc.Nuclide('EU154')

#TRISO Fuel Matrix Materials

buff = openmc.Material(name='Buffer')
buff.set_density('g/cm3', 1.0)
buff.add_element('C', 1.0)
buff.add_s_alpha_beta('c_Graphite')

PyC1 = openmc.Material(name='PyC1')
PyC1.set_density('g/cm3', 1.9)
PyC1.add_element('C', 1.0)
PyC1.add_s_alpha_beta('c_Graphite')

PyC2 = openmc.Material(name='PyC2')
PyC2.set_density('g/cm3', 1.87)
PyC2.add_element('C', 1.0)
PyC2.add_s_alpha_beta('c_Graphite')

SiC = openmc.Material(name='SiC')
SiC.set_density('g/cm3', 3.2)
SiC.add_element('C', 0.5)
SiC.add_element('Si', 0.5)

graphite = openmc.Material()
graphite.set_density('g/cm3', 1.1995)
graphite.add_element('C', 1.0)
graphite.add_s_alpha_beta('c_Graphite')

#Spend Fuel Compounds

uo2 = openmc.Material(name="UO2")
uo2.add_nuclide('U234', 0.0004)
uo2.add_nuclide('U235', 0.0616)
uo2.add_nuclide('U236', 0.0147)
uo2.add_nuclide('U238', 0.9233)
uo2.add_nuclide('O16', 2)
uo2.set_density('g/cm3',10.0)

puo3 = openmc.Material(name="PUO3")
puo3.add_nuclide('Pu238',0.0158)
puo3.add_nuclide('Pu239',0.3789)
puo3.add_nuclide('Pu240',0.3474)
puo3.add_nuclide('Pu241',0.1263)
puo3.add_nuclide('Pu242',0.1316)
puo3.add_nuclide('O16', 3)
puo3.set_density('sum')

cs2o = openmc.Material(name="CS2O")
cs2o.add_nuclide('Cs134',0.43)
cs2o.add_nuclide('Cs137',0.57)
cs2o.add_nuclide('O16', 1)
puo3.set_density('sum')

am = openmc.Material(name="AM")
am.add_nuclide('Am241',1)
am.set_density('sum')

cm = openmc.Material(name="CM")
cm.add_nuclide('Cm244',1)
cm.set_density('sum')

sr = openmc.Material(name="SR")
sr.add_nuclide('Sr90',1)
sr.set_density('sum')

bao = openmc.Material(name="BAO")
bao.add_nuclide('Ba137',1)
bao.add_nuclide('O16', 1)
bao.set_density('sum')

ceo2 = openmc.Material(name="CEO2")
ceo2.add_nuclide('Ce144',1)
ceo2.add_nuclide('O16', 2)
ceo2.set_density('sum')

eu = openmc.Material(name="EU")
eu.add_nuclide('Eu154',1)
eu.set_density('sum')

np = openmc.Material(name="NP")
np.add_nuclide('Np237',1)
puo3.set_density('sum')

#Ambient Air Materials

o16 = openmc.Nuclide('O16') 
air = openmc.Material(name="Air")
air.add_nuclide('O16',1)
air.set_density('sum')

spentFuel = openmc.Material.mix_materials([uo2,puo3,cs2o,am,cm,sr,bao,ceo2,eu,np], [0.9763, 0.019, 0.0007, 0.0002, 0.0001, 0.0019, 0.0002, 0.0006, 0.0001, 0.0008], 'vo')

mats = openmc.Materials([air, spentFuel, buff, PyC1, PyC2, SiC, graphite])
isinstance(mats, list)
mats.export_to_xml()

#Defining geometry

spheres = [openmc.Sphere(r=1.0E-4*r)
    for r in [215., 310., 350., 700.]]

cells = [openmc.Cell(fill=spentFuel, region=-spheres[0]),
         openmc.Cell(fill=buff, region=+spheres[0] & -spheres[1]),
         openmc.Cell(fill=PyC1, region=+spheres[1] & -spheres[2]),
         openmc.Cell(fill=SiC, region=+spheres[2] & -spheres[3]),
         openmc.Cell(fill=PyC2, region=+spheres[3]),]

triso_univ = openmc.Universe(cells=cells)

min_x = openmc.XPlane(x0 = -4, boundary_type='vacuum')
max_x = openmc.XPlane(x0 = +4, boundary_type='vacuum')
min_y = openmc.YPlane(y0 = -4, boundary_type='vacuum')
max_y = openmc.YPlane(y0 = +4, boundary_type='vacuum')
min_z = openmc.ZPlane(z0 = -3, boundary_type='vacuum')
max_z = openmc.ZPlane(z0 = +3, boundary_type='vacuum')

box_region =  +min_x & -max_x & +min_y & -max_y & +min_z & -max_z

trisoCylinder = openmc.ZCylinder(0, 0, r=2.5)
insideCylinder = -trisoCylinder & +min_z & -max_z
outsideCylinder = +trisoCylinder

outer_radius = 425.*1e-4
centers = openmc.model.pack_spheres(radius=outer_radius, region=insideCylinder, pf=0.3, seed=124848351)

trisos = [openmc.model.TRISO(outer_radius, triso_univ, center) for center in centers]

fuelCylinder = openmc.Cell(region=insideCylinder)

fuelFreeCylinder = openmc.ZCylinder(0, 0, r=3)

fuelFreeZone = -fuelFreeCylinder & +min_z & -max_z & +trisoCylinder 

fuelBuffer = openmc.Cell(region=fuelFreeZone)

box = openmc.Cell(region=box_region)

lower_left, upper_right = box.region.bounding_box
shape = (3, 3, 3)
pitch =  (upper_right - lower_left)/shape
lattice = openmc.model.create_triso_lattice(trisos, lower_left, pitch, shape, graphite)

fuelCylinder.fill = lattice
fuelBuffer.fill = graphite
box.fill = air

universe = openmc.Universe(cells=[box,fuelCylinder,fuelBuffer])
geometry = openmc.Geometry(universe)

geometry.export_to_xml()

materials = list(geometry.get_all_materials().values())
openmc.Materials(materials).export_to_xml()

settings = openmc.Settings()
settings.run_mode = 'plot'
settings.export_to_xml()

plot = openmc.Plot.from_geometry(geometry)
plot.filename = 'Triso Cylinder X-Y'
plot.pixels = (1000,1000)
plot.color_by = 'material'
plot.colors = {spentFuel: 'yellow', graphite: 'grey', air: 'lightblue'}

plot.to_ipython_image()

# Set up simulation

point = openmc.stats.Point((0, 0, 0))
src = openmc.IndependentSource(space=point)

settings = openmc.Settings()
settings.source = src
settings.batches = 25
settings.particles = 10000
settings.export_to_xml()

#Setting Up Neutron Tally

# Create a particle filter

neutron_particle_filter = openmc.ParticleFilter(['neutron'])

# Create a surface filter

surface_filter = openmc.SurfaceFilter(bins = fuelFreeCylinder)
 
# Create equal-lethargy energies to put in filter
energies = numpy.logspace(numpy.log10(1e-5), numpy.log10(20.0e6), 501)
e_filter = openmc.EnergyFilter(energies)

# Create tally with energy filter

tallies_file = openmc.Tallies()

tally = openmc.Tally(1)
tally.filters = [e_filter, surface_filter, neutron_particle_filter]
tally.scores = ['current']

#creating a 2D tally in the air

mesh2Dxy = openmc.RegularMesh().from_domain(
    geometry, # the corners of the mesh are being set automatically to surround the geometry
    dimension=[250, 250, 1] # only 1 cell in the Z dimension
)

meshfilter2Dxy = openmc.MeshFilter(mesh2Dxy)
tally2Dxy = openmc.Tally(name='2D_tally')
tally2Dxy.filters = [meshfilter2Dxy]
tally2Dxy.scores = ['flux']

tallies = openmc.Tallies([tally, tally2Dxy])
tallies.export_to_xml()

openmc.run()

sp = openmc.StatePoint('statepoint.25.h5')

t = sp.tallies[1]
flux = t.mean.ravel()
flux_unc = t.std_dev.ravel()

plt.loglog(energies[:-1], flux)
plt.grid()
plt.xlabel('Neutorn Energy [eV]')
plt.ylabel('Neutron Current per Unit Lethargy')

plt.savefig('count')

my_tally = sp.tallies[2]
my_slice = my_tally.get_slice(scores=['flux'])
my_slice.mean.shape = (mesh2Dxy.dimension[0], mesh2Dxy.dimension[1]) # setting the resolution to the mesh dimensions

fig, ax = plt.subplots(figsize=(7.5, 7.5))

# when plotting the 2d data, added the extent is required.
# otherwise the plot uses the index of the 2d data arrays
# as the x y axis
#plot_1 = ax1.imshow(X=my_slice.mean, extent=mesh2Dxy.bounding_box.extent['xy'])

cax = ax.imshow(my_slice.mean,
        extent=mesh2Dxy.bounding_box.extent['xy'],
        origin='lower',
        norm='log')

#ax2 = geometry.plot(
    #outline='only',
    #extent=geometry.bounding_box.extent['xy'],
    #axes=ax1,  # Use the same axis as ax1
    #pixels=10_000_000,  #avoids rounded corners on outline
#)
#ax2.set_xlim(ax1.get_xlim())
#ax2.set_ylim(ax1.get_ylim())
#ax2.set_aspect(ax1.get_aspect())  # Match aspect ratio

fig.colorbar(cax, ax=ax, label='Flux (n/cm^2-s)')
ax.set_xlabel("X Position (cm)")
ax.set_ylabel("Y Position (cm)")
ax.set_title("Flux Distribution in XY Plane")

plt.savefig('flux')








