import numpy as np
from scipy.optimize import fsolve
import matplotlib.pyplot as plt

def WeightedAverage(vals, stds):
    '''
    Calculate weighted average of measurements w/ uncertainty.
    vals --> array of central values
    stds --> array of uncertainties (1 sigma)
    returns average, total uncertainty
    '''
    vals = np.array(vals)
    stds = np.array(stds)
    mu_ = np.sum(vals/stds**2) / np.sum(1/stds**2)
    sig_ = ( 1/sum(1/stds**2) )**0.5
    return mu_, sig_

def InflatedWeightedAverage(vals, stds, plot = False):
    '''
    Calculate inflated weighted average of measurements w/ uncertainty.
    See R. Longland et al, DOI: 10.1103/PhysRevC.85.065809
    vals --> array of central values
    stds --> array of uncertainties (1 sigma)
    plot --> if True, makes a disgnostic plot showing root of chi2/ndf - 1
    returns average, total uncertainty
    '''
    vals = np.array(vals)
    stds = np.array(stds)
    def chi2nu(sigu):
        N = len(vals)
        sigi = (sigu**2 + stds**2)**0.5
        vbar, sbar = WeightedAverage(vals, sigi)
        chi2nu = (1/(N-1)) * sum((vals - vbar)**2 / sigi**2)
        return chi2nu - 1
    sigu = fsolve(chi2nu, np.mean(stds))[0]
    if plot:
        xp = np.linspace(sigu*0.1, sigu*1.9, 10000)
        plt.plot(xp, [chi2nu(x) for x in xp])
        plt.axvline(sigu,ls='--',color='grey')
        plt.axhline(0,ls='--',color='grey')
        plt.show()
    return WeightedAverage(vals, (stds**2+sigu**2)**0.5)
