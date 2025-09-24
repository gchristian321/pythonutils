from numpy import pi, e

def sfactor(z1, z2, m1, m2, ecm, sigma):
    '''
    m1,m2: AMU
    ecm: MeV
    sigma: barn
    twoPiEta from Iliadis, Nucl Phys of Stars, Eq 2.126 p 107
    '''
    twoPiEta = 0.989534*z1*z2*((1/ecm) * m1*m2/(m1+m2))**0.5
    return ecm * sigma * e**twoPiEta

def cross_section(z1,z2,m1,m2,ecm,sfactor):
    '''
    cross section from s factor
    m1,m2: AMU
    ecm: MeV
    sfactor: MeV*b
    returns cx in barns
    twoPiEta from Iliadis, Nucl Phys of Stars, Eq 2.126 p 107
    '''
    twoPiEta = 0.989534*z1*z2*((1/ecm) * m1*m2/(m1+m2))**0.5
    return sfactor / (ecm * e**twoPiEta)
    