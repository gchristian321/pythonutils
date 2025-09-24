from numpy import exp
from ame16 import AME16

def Rate(wg, eres, t9, nuc1, nuc2):
    ''' 
    Calculates resonant reaction rate for a given
    temperature

    wg: resonance strength [eV]
    eres: resonance energy [MeV]
    t9: temperature [GK]
    M1: mass of reactant 1 [amu] (default 4He)
    M2: mass of reactant 2 [amu] (default 22Ne)
    returns: the value of the strength
    '''
    a = AME16()
    M1 = a.AMU(nuc1)
    M2 = a.AMU(nuc2)
    mu = M1*M2 / (M1 + M2)
    return 1.5399e5 * pow(mu*t9, -3./2) * wg * exp(-11.605*eres/t9)
