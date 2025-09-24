# -*- coding: utf-8 -*-
"""
Created on Mon Aug 31 10:53:59 2020

@author: gregc
"""
from os.path import dirname, join
import pandas as pd
from numpy import sqrt, pi, log, sinh, arcsin
from scipy.constants import physical_constants

class AME16:
    df_ = None
    AMUeV_ = physical_constants['atomic mass unit-electron volt relationship'][0]
    electronMass_ = physical_constants['electron mass in u'][0]
    elementSymbols_ = ['n','H','He','Li','Be','B','C','N','O','F','Ne','Na','Mg','Al','Si','P','S','Cl','Ar','K','Ca','Sc','Ti','V'\
,'Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge','As','Se','Br','Kr','Rb','Sr','Y','Zr','Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd','\
In','Sn','Sb','Te','I','Xe','Cs','Ba','La','Ce','Pr','Nd','Pm','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm','Yb','Lu','Hf','Ta','W'\
,'Re','Os','Ir','Pt','Au','Hg','Tl','Pb','Bi','Po','At','Rn','Fr','Ra','Ac','Th','Pa','U','Np','Pu','Am','Cm','Bk','Cf','Es','\
Fm','Md','No','Lr','Rf','Db','Sg','Bh','Hs','Mt','Ds','Rg','Cn','Nh','Fl','Mc','Lv','Ts','Og']
    def __init__(self,ameFile='default'):
        '''
        Create instance of AME16 class.
        argument: ameFile -- if 'default', use file provided with your library.
        Otherwise, optionally specify the path of a mass file in standard
        AME format.
        '''
        if ameFile == 'default':
            ameFile = join(dirname(__file__), 'mass16.csv')

        # Read the experimental data into a Pandas DataFrame.
        if ameFile[-4:] == '.csv':
            self.df_ = pd.read_csv(ameFile)
        else:
            self.df_ = pd.read_fwf(
                ameFile, usecols=(2,3,4,18,20),
                names=('N', 'Z', 'A', 'massHead', 'massTrail'),
                widths=(1,3,5,5,5,1,3,4,1,13,11,11,9,1,2,11,9,1,3,1,12,11,1),
                header=38,
                index_col=False)
            # Extrapolated values are indicated by '#' in place
            # of the decimal place, so the avEbind column won't
            # be numeric. Coerce to float and drop these entries.
            self.df_['massTrail'] = pd.to_numeric(
                self.df_['massTrail'], errors='coerce')
            self.df_ = self.df_.dropna()
            electronMass = physical_constants['electron mass in u'][0]
            self.df_['mass'] = self.df_['massHead'] + \
            self.df_['massTrail']/1e6 - self.df_['Z'] * electronMass
    ##
    ## Private functions
    def WriteCSV_(self,fname):
        self.df_.to_csv(fname)
    def ConvertSymbol_(self,symb):
        if symb == 'n':
            return '1n'
        if symb == 'p':
            return '1H'
        if symb == 'd':
            return '2H'
        if symb == 't':
            return '3H'
        if symb == 'a':
            return '4He'
        return symb
    def ParseSymbol_(self,s):
        s = self.ConvertSymbol_(s)
        aval=''
        eval=''
        for i in range(len(s)):
            if s[i].isdigit():
                aval += s[i]
            else:
                eval=s[i:]
                break
        return int(aval), self.elementSymbols_.index(eval)
    ##
    ## Public functions
    def Aval(self,symb):
        A,Z=self.ParseSymbol_(symb)
        return A
    def Zval(self,symb):
        A,Z=self.ParseSymbol_(symb)
        return Z
    def Symbol(self,A,Z):
        elem = self.elementSymbols_[Z]
        return str(A)+elem
    def AMU(self,AorSymb,zVal=None, isomer=False, atomic=False):
        '''
        param: AorSymb -- either array of [A,Z] or string 
        of symbol (like "4He"), or the A value. Note that symbol
        can be p,d,t,a for 1,2,3H,4He.
        param: zVal -- value of Z if AorSymb specifies the A value
        '''
        symbol = False
        if zVal is None and isinstance(AorSymb,str) == True:
            if AorSymb == '26mAl':
                return self.AMU('26Al',isomer = True)
            A,Z = self.ParseSymbol_(AorSymb)
            symbol = True
        elif zVal is not None:
            A=AorSymb
            Z=zVal
        else:
            A=AorSymb[0]
            Z=AorSymb[1]
        dfAZ = self.df_[(self.df_['A']==A) & (self.df_['Z']==Z)]
        if len(dfAZ) == 1:
            if isomer is False:
                if atomic is False:
                    return float(dfAZ['mass'])
                else:
                    return float(dfAZ['mass']) + Z*self.electronMass_
            else:
                if A == 26 and Z == 13:
                    if atomic is False:
                        return float(dfAZ['mass']) + 228.31e3/self.AMUeV_
                    else:
                        return float(dfAZ['mass']) + 228.31e3/self.AMUeV_ + Z*self.electronMass_
                else:
                    print("Error: Only 26mAl supported for isomers!")
                    return None
        else:
            print("Error: bad symbol: \"%s\"" % (AorSymb)) if symbol else\
            print("Error: bad (A,Z):", AorSymb,zVal) 
            return None
    def eV(self,AorSymb,zVal=None, isomer=False,atomic=False):
        amu = self.AMU(AorSymb,zVal,isomer,atomic)
        return None if amu is None else amu*self.AMUeV_*1e+0
    def keV(self,AorSymb,zVal=None, isomer=False,atomic=False):
        amu = self.AMU(AorSymb,zVal,isomer,atomic)
        return None if amu is None else amu*self.AMUeV_*1e-3
    def MeV(self,AorSymb,zVal=None, isomer=False,atomic=False):
        amu = self.AMU(AorSymb,zVal,isomer,atomic)
        return None if amu is None else amu*self.AMUeV_*1e-6
    def GeV(self,AorSymb,zVal=None, isomer=False,atomic=False):
        amu = self.AMU(AorSymb,zVal,isomer,atomic)
        return None if amu is None else amu*self.AMUeV_*1e-9
    def MassExcess(self,nucleus):
        '''
        Return mass excess in MeV (including electrons)
        @param nucleus -> nuclear symbol (e.g. '23Mg')
        '''
        MeV_ = self.MeV(nucleus)
        if MeV_ is None:
            return None
        A,Z = self.ParseSymbol_(nucleus)
        return MeV_ - (A - Z * self.electronMass_)*self.AMUeV_*1e-6
    def Lab2CM(self,beam,target,Elab):
        m1 = self.MeV(beam)
        m2 = self.MeV(target)
        T1 = Elab
#        Ecm = sqrt(m1**2 + m2**2 + 2*m2*(m1 + T1))
        Ecm = (m1**2 + m2**2 + 2*m2*(m1 + T1))**0.5
        return Ecm - m1 - m2
    def CM2Lab(self,beam,target,Tcm):
        m1 = self.MeV(beam)
        m2 = self.MeV(target)
        Ecm = Tcm + m1 + m2
        Tlab = (Ecm**2 - m1**2 - m2**2)/(2*m2) - m1
        return Tlab
    def DeBroglieWavelength(self,nuc1,nuc2,Eres):
        '''
        Calculates deBroglie wavelenth of a resonance system.
        nuc1, nuc2: symbols of the resonant subsystems (e.g. "16", "p")
        Eres in MeV
        Output in cm
        '''
        m1 = self.MeV(nuc1)
        m2 = self.MeV(nuc2)
        mu = m1*m2/(m1+m2)
        hbarc = 100*1e-6*physical_constants['Planck constant in eV/Hz'][0] *\
        physical_constants['speed of light in vacuum'][0]/ (2*pi) # MeV*cm
        return 2*pi*hbarc/sqrt(2*mu*Eres)
    def DeBroglieWavelength2_Barns(self,nuc1,nuc2,Eres):
        '''
        Calculates square of deBroglie wavelenth for a resonance system.
        nuc1, nuc2: symbols of the resonant subsystems (e.g. "16", "p")
        Eres in MeV
        Output in barns
        '''
        wl = self.DeBroglieWavelength(nuc1,nuc2,Eres)
        return wl**2 * 1e24

    def MaxEx(self,ebeam,nuc1,nuc2,nuc3,nuc4=None):
        '''
        Calculate maximum recoil (nuc4) excitation energy for a reaction
        nuclei 1,2,3, means beam,target,light ejectile, heavy recoil
        If nuc4==None, it is calculated automatically from particle
        conservation
        ebeam is the lab beam energy (of nuc1) in MeV
        returns maximum excitation energy of nuc4, for the specified ebeam
        '''
        Q = self.Qval(nuc1,nuc2,nuc3,nuc4,quiet=True)
        ecm = self.Lab2CM(nuc1,nuc2,ebeam)
        return ecm + Q

    # def MaxLabAngle(self,ebeam,nuc1,nuc2,nuc3,nuc4=None,ex4=0.):
    #     '''
    #     def MaxLabAngle(self,ebeam,nuc1,nuc2,nuc3,nuc4=None):
    #     '''
    #     A1,Z1=self.ParseSymbol_(nuc1)
    #     A2,Z2=self.ParseSymbol_(nuc2)
    #     A3,Z3=self.ParseSymbol_(nuc3)
    #     if nuc4 is None:
    #         A4=A1+A2-A3
    #         Z4=Z1+Z2-Z3
    #         nuc4 = self.Symbol(A4,Z4)
    #     m1 = self.MeV(nuc1)
    #     m2 = self.MeV(nuc2)
    #     m3 = self.MeV(nuc3)
    #     m4 = self.MeV(nuc4) + ex4

    #     s = (m1+m2)**2 + 2*m1*ebeam
    #     pcm  = sqrt( ((s-m1**2-m2**2)**2 - 4*m1**2*m2**2)/(4*s) )
    #     pcmp = sqrt( ((s-m3**2-m4**2)**2 - 4*m3**2*m4**2)/(4*s) )
    #     xi   = log( (pcm + sqrt(m1**2 + pcm**2))/m1 )
    #     if m3**2 * (sinh(xi))**2 > pcmp**2:
    #         return (180/pi)*arcsin(pcmp/(m3*sinh(xi)))
    #     else:
    #         return 180            
    
    def Qval(self,nuc1,nuc2,nuc3,nuc4=None,ex4=0.,quiet=False):
        '''
        Calculate Q_value of reaction in MeV
        nuclei 1,2,3, means beam,target,light ejectile, heavy recoil
        If nuc4==None, it is calculated automatically from particle
        conservation
        ex4 is excitation energy of the heavy recoil, specified in MeV
        '''
        A1,Z1=self.ParseSymbol_(nuc1)
        A2,Z2=self.ParseSymbol_(nuc2)
        A3,Z3=self.ParseSymbol_(nuc3)
        if nuc4 is None:
            A4=A1+A2-A3
            Z4=Z1+Z2-Z3
            nuc4 = self.Symbol(A4,Z4)
        else:
            A4,Z4=self.ParseSymbol_(nuc4)
        Q = self.MeV(A1,Z1) + self.MeV(A2,Z2) - \
            (self.MeV(A3,Z3) + self.MeV(A4,Z4) + ex4)
        print("Q-value for %s(%s,%s)%s[Ex=%.6f]" %
              (nuc2,nuc1,nuc3,nuc4,ex4))
        return Q
    def ProtonSeparation(self,nuc):
        ''' Calculate proton separation energy of given nucleus.
        Returns separation energy in MeV.
        '''
        A,Z=self.ParseSymbol_(nuc)
        return self.MeV(A-1,Z-1) + self.MeV("p") - self.MeV(A,Z)
    def NeutronSeparation(self,nuc):
        ''' Calculate neutron separation energy of given nucleus.
        Returns separation energy in MeV.
        '''
        A,Z=self.ParseSymbol_(nuc)
        return self.MeV(A-1,Z) + self.MeV("n") - self.MeV(A,Z)
    def AlphaSeparation(self,nuc):
        ''' Calculate alpha separation energy of given nucleus.
        Returns separation energy in MeV.
        '''
        A,Z=self.ParseSymbol_(nuc)
        return self.MeV(A-4,Z-2) + self.MeV("a") - self.MeV(A,Z)
        
