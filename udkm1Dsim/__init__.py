import pint

from .simulations.heat import Heat
from .simulations.magnetization import LLB, LLG, Magnetization, iLLG
from .simulations.magnetoelastic import MagnetoElastic
from .simulations.magnetooptics import PolarMOKE
from .simulations.phonons import Phonon, PhononAna, PhononNum
from .simulations.simulation import Simulation
from .simulations.xrays import Xray, XrayDyn, XrayDynMag, XrayKin
from .structures.atoms import Atom, AtomMixed
from .structures.layers import AmorphousLayer, Layer, UnitCell, Vacuum
from .structures.structure import Structure

u = pint.get_application_registry()
u.formatter.default_format = '.4g~P'
Q_ = u.Quantity

__all__ = ['Atom', 'AtomMixed', 'Layer', 'Vacuum', 'AmorphousLayer', 'UnitCell', 'Structure',
           'Simulation', 'Heat', 'Phonon', 'PhononNum', 'PhononAna', 'Magnetization', 'LLG',
           'iLLG', 'LLB', 'MagnetoElastic', 'PolarMOKE', 'Xray', 'XrayKin', 'XrayDyn',
           'XrayDynMag', 'u', 'Q_']

__version__ = '2.4.1'
