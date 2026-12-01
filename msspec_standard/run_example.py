"""Minimal MsSpec PED smoke test (no GUI). Run with _venv python."""
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import center_cluster, cut_sphere, cut_plane, get_atom_index

a0 = 3.6
cluster = bulk('Cu', a=a0, cubic=True).repeat((2, 2, 2))
center_cluster(cluster)
cluster = cut_sphere(cluster, radius=a0 + 0.01)
cluster = cut_plane(cluster, z=0.1)
cluster.absorber = get_atom_index(cluster, 0, 0, -a0)
print(f"atoms={len(cluster)} absorber={cluster.absorber}")

calc = MSSPEC(spectroscopy='PED', folder='./calc_example', txt=None)
calc.set_atoms(cluster)
data = calc.get_theta_scan(level='2p3/2', theta=np.linspace(-10, 10, 3), kinetic_energy=500.0)
print(f"dsets={len(data)} rows={len(data[-1].cross_section)} xsec={list(data[-1].cross_section)}")
# data.save('example.hdf5')  # uncomment to save HDF5
# calc.shutdown()  # uncomment to delete ./calc_example
print("OK")
