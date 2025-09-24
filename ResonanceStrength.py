from ame16 import ame16
_ame = ame16


def CalculateResonanceStrength(nuc_beam, nuc_target, Eres, epsilon_lab, yield_):
    '''
    Eres: MeV (center-of-mass)
    epsilon_lab: eV * cm^2
    Returns resonance strength in eV
    '''
    mbeam   = _ame.AMU(nuc_beam)
    mtarget = _ame.AMU(nuc_target)
    lambda_ = _ame.DeBroglieWavelength( # cm^2
        nuc_beam, nuc_target, Eres) 
    wg = 2.*epsilon_lab*yield_ / lambda_**2
    wg *= (mtarget / (mbeam+mtarget))
    return wg


def CalculateYield(nuc_beam, nuc_target, Eres, epsilon_lab, wg):
    '''
    Eres: MeV (center-of-mass)
    epsilon_lab: eV * cm^2
    wg: resonance strength / eV
    Returns yield per beam particle
    '''
    mbeam   = _ame.AMU(nuc_beam)
    mtarget = _ame.AMU(nuc_target)
    lambda_ = _ame.DeBroglieWavelength( # cm^2
        nuc_beam, nuc_target, Eres)

    return wg * ((mbeam+mtarget)/mtarget) * lambda_**2 / (2*epsilon_lab)


def CalculateYieldPerHour(nuc_beam, nuc_target, Eres, epsilon_lab, wg, beam_rate):
    '''
    Eres: MeV (center-of-mass)
    epsilon_lab: eV * cm^2
    wg: resonance strength / eV
    beam_rate: beam rate in pps
    Returns yield per hour
    '''
    y = CalculateYield(nuc_beam,nuc_target,Eres,epsilon_lab,wg)
    return y * beam_rate * 3600

def CalculateYieldPerDay(nuc_beam, nuc_target, Eres, epsilon_lab, wg, beam_rate):
    '''
    Eres: MeV (center-of-mass)
    epsilon_lab: eV * cm^2
    wg: resonance strength / eV
    beam_rate: beam rate in pps
    Returns yield per day
    '''
    y = CalculateYieldPerHour(nuc_beam,nuc_target,Eres,epsilon_lab,wg,beam_rate)
    return y * 24
