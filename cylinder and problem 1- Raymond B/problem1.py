import matplotlib.pyplot as plt
import openmc
import numpy as numpy

#openmc.config['cross_sections'] = '/home/rayjbryant/Desktop/Penn State Nuclear Engineering MEng/Spring 2026/NUCE 408/Project/Project Codebase/Main/HW4 Problem 1/cross_sections.xml'

#Spent Fuel Materials

pu239 = openmc.Nuclide('PU239')
pu240 = openmc.Nuclide('PU240')
pu241 = openmc.Nuclide('PU241')
ga = openmc.Element('Ga')

#TRISO Fuel Matrix Materials

alloy = openmc.Material(name="alloy")
alloy.add_nuclide('Pu239',3.7047e-02)
alloy.add_nuclide('Pu240',1.7512e-03)
alloy.add_nuclide('Pu241',1.1674e-04)
alloy.add_nuclide('Ga69', 1.3752e-03)
alloy.set_density('g/cm3', 15.61)

#Ambient Air Materials

o16 = openmc.Nuclide('O16')
air = openmc.Material(name="air")
air.add_nuclide('O16',1)
air.set_density('g/cm3', 0.001225)

materials = openmc.Materials([air, alloy])
materials.cross_sections = '/home/rayjbryant/Documents/Penn State Nuclear Engineering MEng/Spring 2026/NUCE 408/Project/Project Codebase/Main/HW4 Problem 1/endfb-viii.1-hdf5/cross_sections.xml'
materials.export_to_xml()

#Defining geometry

sphere = openmc.Sphere(r=6.8349)

assembly = openmc.Cell(1, 'assembly')
assembly.fill = alloy
assembly.region = -sphere

min_x = openmc.XPlane(x0 = -10, boundary_type='vacuum')
max_x = openmc.XPlane(x0 = +10, boundary_type='vacuum')
min_y = openmc.YPlane(y0 = -10, boundary_type='vacuum')
max_y = openmc.YPlane(y0 = +10, boundary_type='vacuum')
min_z = openmc.ZPlane(z0 = -10, boundary_type='vacuum')
max_z = openmc.ZPlane(z0 = +10, boundary_type='vacuum')

box_region =  +min_x & -max_x & +min_y & -max_y & +min_z & -max_z & +sphere
box = openmc.Cell(2, 'air')
box.fill = air
box.region = box_region

root = openmc.Universe(cells=(box, assembly))
geometry = openmc.Geometry(root)

geometry.export_to_xml()

settings = openmc.Settings()
settings.run_mode = 'plot'
settings.export_to_xml()

plot = openmc.Plot.from_geometry(geometry)
plot.basis = 'xy'
plot.filename = 'Sphere X-Y'
plot.pixels = (1000,1000)
plot.color_by = 'material'
plot.colors = {alloy: 'grey', air: 'lightblue'}

plot.to_ipython_image()

plot = openmc.Plot.from_geometry(geometry)
plot.basis = 'xz'
plot.filename = 'Sphere X-Z'
plot.pixels = (1000,1000)
plot.color_by = 'material'
plot.colors = {alloy: 'grey', air: 'lightblue'}

plot.to_ipython_image()

# Set up simulation

settings = openmc.Settings()
settings.batches = 50
settings.particles = 1000
settings.export_to_xml()

#Setting Up Neutron Tally

# Create a particle filter

neutron_particle_filter = openmc.ParticleFilter(['neutron'])

# Create a surface filter

surface_filter = openmc.SurfaceFilter(bins = sphere)
 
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

sp = openmc.StatePoint('statepoint.50.h5')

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

cax = ax.imshow(my_slice.mean,
        extent=mesh2Dxy.bounding_box.extent['xy'],
        origin='lower',
        norm='log')

fig.colorbar(cax, ax=ax, label='Flux (n/cm^2-s)')
ax.set_xlabel("X Position (cm)")
ax.set_ylabel("Y Position (cm)")
ax.set_title("Flux Distribution in XY Plane")

plt.savefig('flux')






