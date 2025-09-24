from numpy import array
import scipy.constants as sc
from ame16 import ame16


# Get Energy of Gamow Peak, from Temperature
def GamowPeak(T9, p1, p2):
    Z1 = ame16.ParseSymbol_(ame16.ConvertSymbol_(p1))[1]
    Z2 = ame16.ParseSymbol_(ame16.ConvertSymbol_(p2))[1]
    M1 = ame16.AMU(p1)
    M2 = ame16.AMU(p2)
    return 122. * (Z1*Z1*Z2*Z2*T9*T9*M1*M2/(M1+M2))**(1./3)
                   
# Get Full Sigma Width of Gamow Peak, from Temperature
def GamowWidth(T9, p1, p2):
    Z1 = ame16.ParseSymbol_(ame16.ConvertSymbol_(p1))[1]
    Z2 = ame16.ParseSymbol_(ame16.ConvertSymbol_(p2))[1]
    M1 = ame16.AMU(p1)
    M2 = ame16.AMU(p2)
    return 236.8*(Z1*Z1*Z2*Z2*(T9**5)*M1*M2/(M1+M2))**(1./6)
                 
# Range of Gamow Window for one or two Temps
# T9 number --> 1 temp, T9 [low,high] --> 2 temps
def PrintGamowRange(T9, p1, p2):
    if hasattr(T9, '__len__') is False or len(T9) == 1:
        if hasattr(T9, '__len__'):
            T9 = T9[0]
        pk = GamowPeak(T9,p1,p2)
        delta = GamowWidth(T9,p1,p2)
        Sp = ame16.keV(p1) + ame16.keV(p2) - ame16.keV(ame16.Aval(p1)+ame16.Aval(p2),ame16.Zval(p1)+ame16.Zval(p2))
        print("Low\tPeak\tHigh")
        print("%.3g\t%.3g\t%.3g\t [CM energies in MeV]" %
              ((pk-delta/2)/1e3,pk/1e3,(pk+delta/2)/1e3))
        print("%.3g\t%.3g\t%.3g\t [Ex energies in MeV]" %
              tuple( (array([pk-delta/2,pk,pk+delta/2]) + Sp)/1e3 ))
        print("%.3g\t%.3g\t%.3g\t [%s --> %s beam energies in MeV]" %
              (ame16.CM2Lab(p1,p2,pk-delta/2)/1e3,
               ame16.CM2Lab(p1,p2,pk)/1e3,
               ame16.CM2Lab(p1,p2,pk+delta/2)/1e3, p1, p2))
        print("%.3g\t%.3g\t%.3g\t [%s --> %s beam energies in MeV]" %
              (ame16.CM2Lab(p2,p1,pk-delta/2)/1e3,
               ame16.CM2Lab(p2,p1,pk)/1e3,
               ame16.CM2Lab(p2,p1,pk+delta/2)/1e3, p2, p1))
    else:
        T9a = T9[0]
        T9b = T9[1]
        pka = GamowPeak(T9a,p1,p2)
        deltaa = GamowWidth(T9a,p1,p2)
        pkb = GamowPeak(T9b,p1,p2)
        deltab = GamowWidth(T9b,p1,p2)
        print("Low\tHigh")
        print("%.2f\t%.2f\t [CM energies in keV]" % (pka-deltaa/2, pkb+deltab/2))
        print("%.2f\t%.2f\t [%s --> %s beam energies in MeV]" %
              (ame16.CM2Lab(p1,p2,pka-deltaa/2)/1e3,
               ame16.CM2Lab(p1,p2,pkb+deltab/2)/1e3, p1, p2))
        print("%.2f\t%.2f\t [%s --> %s beam energies in MeV]" %
              (ame16.CM2Lab(p2,p1,pka-deltaa/2)/1e3,
               ame16.CM2Lab(p2,p1,pkb+deltab/2)/1e3, p2, p1))

