from numpy import sqrt, pi, array
from .coull import coull
from ame16 import AME16

## hbar*c in eV*fm
hbarc = 197326980.41522202

def penet(nuc1, nuc2, Eres, L, r0=1.25):
      '''
      Calculate penetrability for given nuclei,
      resonance energy, and L value. This can then
      be used to calculate partial widths.

      --Parameters--
      nuc1: symbol for nucleus 1 (e.g. "14O")
      nuc2: symbol for nucleus 2 (e.g. "4He")
      Eres: resonance energy in MeV
      L: orbital angular momentum value (0,1,2,3,4)
      r0: radius parameter (default: 1.25 fm)

      --Returns--
      Penetrability, P_L (dimensionless)
      '''
      ame = AME16()
      m1 = ame.AMU(nuc1)
      m2 = ame.AMU(nuc2)
      a1 = ame.Aval(nuc1)
      a2 = ame.Aval(nuc2)
      z1 = ame.Zval(nuc1)
      z2 = ame.Zval(nuc2)
      s = r0 * (pow(a1, 1./3) + pow(a2, 1./3))
      redmass = m1*m2/(m1+m2)
      eta = 0.157486*z1*z2*sqrt((redmass)/Eres)
      rho = 0.218734*s*sqrt((redmass)*Eres)
      if hasattr(Eres, '__len__'):
            pene=[]
            for i in range(len(Eres)):
                  if hasattr(L, '__len__'):
                        if len(L) == len(Eres):
                              lval = L[i]
                        else:
                              print("ERROR: if L is an array it must have the same length as Eres.")
                              return None
                  else:
                        lval = L
                  fl,fpl,gl,gpl=coull(lval*1.,eta[i],rho[i])
                  pene.append(rho[i]/(fl**2+gl**2))
            pene = array(pene)
      else:
            fl,fpl,gl,gpl=coull(L*1.,eta,rho)
            pene = rho/(fl**2+gl**2)
      return pene

def AlphaWidth(nuc, Eres, L, C2S=1, r0=1.25):
      '''
      Calculate alpha width using presctiption in Hu et al, 
      PRC 90, 025803 (2014) (given on p. 5)

      -- Parameters --
      nuc: symbol of the "core nucleus" (state is in system core + alpha)
      Eres: resonance energy in MeV
      L: value of L for the alpha particle
      C2S: spectroscopic factor
      r0: radius parameter in fm (when in doubt, choose 1.25)
      -- Returns --
      alpha-particle width in eV
      '''
      nuc1 = nuc
      nuc2 = "4He"
      P = penet(nuc1,nuc2,Eres,L,r0)
      ame = AME16()
      m1 = ame.eV(nuc1)
      m2 = ame.eV(nuc2)
      a1 = ame.Aval(nuc1)
      a2 = ame.Aval(nuc2)
      R = r0 * (pow(a1, 1./3) + pow(a2, 1./3))
      mu = m1*m2/(m1+m2)
      return 3*C2S*P*hbarc**2/(mu*R**2) # width in eV
      
def ProtonWidth(nuc, Eres, L, C2S=1, r0=1.25, theta2_sp=0.6):
      '''
      Calculate proton width using presctiption in C. Iliadis, 
      NPA 618, p. 166 (1997)
      nuc: symbol of the "core nucleus" (state is in system core + p)
      Eres: resonance energy in MeV
      L: value of L for the proton
      C2S: spectroscopic factor
      r0: radius parameter in fm (when in doubt, choose 1.25)
      theta2_sp: single-particle dimensionless reduced width
      (Iliadis recommends 0.6, so choose this if in doubt)
      returns: proton width in eV
      '''
      nuc1 = nuc
      nuc2 = "1H"
      P = penet(nuc1,nuc2,Eres,L,r0)
      ame = AME16()
      m1 = ame.eV(nuc1)
      m2 = ame.eV(nuc2)
      a1 = ame.Aval(nuc1)
      a2 = ame.Aval(nuc2)
      R = r0 * (pow(a1, 1./3) + pow(a2, 1./3))
      mu = m1*m2/(m1+m2)
      return 2*C2S*theta2_sp*P*hbarc**2/(mu*R**2) # width in eV
