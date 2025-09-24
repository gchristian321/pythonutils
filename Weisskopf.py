

def GammaWidth(A, Eg, L, omega):
    '''
    Parameters: A: mass number of nucleus
                Eg: gamma ray energy
                L: l-value of transition
                omega: "M" or "E"
    Returns: Weisskopf estimate of Gamma-ray partial width in eV
    '''
    if omega == "E":
        if   L == 1:
            return 6.8e-2*pow(A,2./3)*pow(Eg, 2.*L+1)
        elif L==2:
            return 4.9e-8*pow(A,4./3)*pow(Eg, 2.*L+1)
        elif L==3:
            return 2.3e-14*pow(A,2.)*pow(Eg, 2.*L+1)
        else:
            return None
    elif omega == "M":
        if   L == 1:
            return 2.1e-2*pow(Eg, 2.*L+1)
        elif L==2:
            return 1.5e-8*pow(A,2./3)*pow(Eg, 2.*L+1)
        elif L==3:
            return 6.8e-15*pow(A,4./3)*pow(Eg, 2.*L+1)
        else:
            return None
