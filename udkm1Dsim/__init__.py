from pint import UnitRegistry
u = UnitRegistry()
u.formatter.default_format = '.4g~P'
Q_ = u.Quantity
from .structures.atoms import Atom, AtomMixed
from .structures.layers import Layer, AmorphousLayer, UnitCell
from .structures.structure import Structure
from .simulations.simulation import Simulation
from .simulations.heat import Heat
from .simulations.phonons import Phonon, PhononNum, PhononAna
from .simulations.magnetization import Magnetization, LLB
from .simulations.xrays import Xray, XrayKin, XrayDyn, XrayDynMag

# --- added on top of upstream; see ../PROVENANCE.md ------------------------
# Numba-accelerated drop-ins for heat diffusion and strain propagation only.
# Each subclasses the stock class above and overrides only its inner solve,
# so caching, hashing, the excitation setter and the absorption profile are
# inherited rather than reimplemented. The kernels they call live in the
# `fast` subpackage, which never imports udkm1Dsim.
from .simulations.heat_numba import HeatNumba
from .simulations.phonons_numba import PhononNumba
from . import fast

__all__ = ['Atom', 'AtomMixed', 'Layer', 'AmorphousLayer', 'UnitCell', 'Structure',
           'Simulation', 'Heat', 'Phonon', 'PhononNum', 'PhononAna', 'Magnetization', 'LLB',
           'Xray', 'XrayKin', 'XrayDyn', 'XrayDynDebyeWaller', 'XrayDynMag', 'u', 'Q_',
           'HeatNumba', 'PhononNumba', 'fast']

__version__ = '2.4.0'
