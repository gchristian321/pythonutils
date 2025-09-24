from numpy import *
from ame16 import ame16
import fourvectors as lv

deg = pi/180

def CalculateTwoBody(P0,M1,M2,thetacm,phicm):
    ''' Calculates two body kinematics.
    P0: 4-vector (len 4 array) of initial particle [lab frame]
    M1: mass (including excitation) of particle 1
    M2: mass (including excitation) of particle 2
    thetacm: center-of-mass theta angle of the emission [deg]
    phicm: center-of-mass phi angle of the emission [deg]
    returns: (4-vector particle 1, 4-vector particle 2) [lab frame]
    '''
    bv   = lv.boostVector(P0)
    S    = lv.m2(P0)
    Pcm = sqrt( ((S - M1**2 - M2**2)**2 - (4 * M1**2 * M2**2)) / (4*S) )
    E1cm = lv.p2e(Pcm,M1)*cos(0*thetacm) # cos(0*thetacm) converts to array if needed
    E2cm = lv.p2e(Pcm,M2)*cos(0*thetacm)        
    P1cm = lv.FourMomentum(Pcm*sin(pi-thetacm*deg)*cos(phicm*deg),
                           Pcm*sin(pi-thetacm*deg)*sin(phicm*deg),
                           Pcm*cos(pi-thetacm*deg),
                           E1cm)        
    P2cm = lv.FourMomentum(Pcm*sin(thetacm*deg)*cos(phicm*deg),
                           Pcm*sin(thetacm*deg)*sin(phicm*deg),
                           Pcm*cos(thetacm*deg),
                           E2cm)
#    print(Pcm,E1cm,P1cm,P2cm,sep='\n')
    return lv.boost(P1cm,bv), lv.boost(P2cm,bv)                         

class TwoBodyReaction:
    ''' Class for calculating two-body reaction kinematics
    '''
    def __init__(self,ebeam,n1,n2,n3,n4,ex3=0.,ex4=0.):
        '''
        n1,n2,n3,n4: nuclear symbol (e.g., "12C") for beam,target,target-like,beam-like
        ebeam: beam kinetic energy in MeV
        ex3,ex4: excitation energy of n3,n4 in MeV
        '''
        def mass_(n):
            return ame16.MeV(n) if n != 'g' else 0.
        self._P1 = lv.FourMomentum(0,0,lv.ekin2p(ebeam,mass_(n1)),ebeam+mass_(n1))
        self._P2 = lv.FourMomentum(0,0,0,mass_(n2))
        self._M3 = mass_(n3)
        self._M4 = mass_(n4)
        self._Ex3=ex3
        self._Ex4=ex4

    @property
    def P1(self):
        return self._P1
    @property
    def P2(self):
        return self._P2
    @property
    def M1(self):
        return self.P1.m()
    @property
    def M2(self):
        return self.P2.m()
    @property
    def M3(self):
        return self._M3
    @property
    def M4(self):
        return self._M4
    @property
    def Ex3(self):
        return self._Ex3
    @property
    def Ex4(self):
        return self._Ex4
    
    def Shoot(self,thetacm,phicm=0):
        '''
        Returns (P3,P4) [4-momentum of target-like, beam-like]
        thetacm: center-of-mass theta angle in degrees
        phicm: center-of-mass phi angle in degrees
        '''       
        P0 = self.P1+self.P2
        return CalculateTwoBody(P0,self.M3+self.Ex3,self.M4+self.Ex4,thetacm,phicm)
                        
    def KinematicLines(self,thetastep=1,thetamin=0,thetamax=180):
        ''' get kinematic line for beam-like and target-like
        returns [theta_lab3], [Elab3], [theta_lab4], [Elab4]
        thetamin(,max,step): minimum, maximum, step-size of
        COM angle in degrees; min inclusive, max exclusive
        '''
        thcm  = arange(thetamin,thetamax,thetastep,float)
        P3,P4 = self.Shoot(thcm)
        return lv.theta(P3)/deg,lv.ekin(P3),lv.theta(P4)/deg,lv.ekin(P4)

    def KinematicLine3(self,thetastep=1,thetamin=0,thetamax=180):
        ''' get kinematic line for target-like
        returns [theta_lab], [Elab]
         thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        t3,e3,t4,e4=self.KinematicLines(thetastep,thetamin,thetamax)
        return t3,e3

    def KinematicLine4(self,thetastep=1,thetamin=0,thetamax=180):
        ''' get kinematic line for beam-like
        returns [theta_lab], [Elab]
        thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        t3,e3,t4,e4=self.KinematicLines(thetastep,thetamin,thetamax)
        return t4,e4

    def ThetaCmThetaLab3(self,thetastep=1,thetamin=0,thetamax=180):
        ''' convert theta_cm to theta_lab (particle 3)
        returns [theta_cm], [theta_lab]
        thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        thcm  = arange(thetamin,thetamax,thetastep,float)
        P3,P4 = self.Shoot(thcm)
        return thcm, lv.theta(P3)/deg

    def ThetaCmThetaLab4(self,thetastep=1,thetamin=0,thetamax=180):
        ''' convert theta_cm to theta_lab (particle 4)
        returns [theta_cm], [theta_lab]
        thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        thcm  = arange(thetamin,thetamax,thetastep,float)
        P3,P4 = self.Shoot(thcm)
        return thcm, lv.theta(P4)/deg
        

def ElasticScattering(ebeam,n1,n2):
    return TwoBodyReaction(ebeam,n1,n2,n2,n1)

class TwoBodyDecay:
    ''' Class for calculating two-body decay kinematics
    '''
    def __init__(self,P0,n1,n2):
        '''
        P0: 4-momentum of initial particle (length- numpy array: [px,py,pz,e])
        n1,n2: nuclear symbol (e.g., "12C") for final1,final2
        '''
        self._P0 = P0
        self._M1 = ame16.MeV(n1) if n1 != 'g' else 0.
        self._M2 = ame16.MeV(n2) if n2 != 'g' else 0.

    @property
    def P0(self):
        return self._P0
    @property
    def M1(self):
        return self._M1
    @property
    def M2(self):
        return self._M2

    def Shoot(self,thetacm,phicm=0):
        '''
        Returns (P1,P2) [4-momentum of respective decay particles]
        thetacm: center-of-mass theta angle in degrees
        phicm: center-of-mass phi angle in degrees
        '''
        return CalculateTwoBody(self.P0,self.M1,self.M2,thetacm,phicm)

    def KinematicLines(self,thetastep=1,thetamin=0,thetamax=180):
        ''' get kinematic line for both products
        returns [theta_lab], [Elab]
        thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        thcm  = arange(thetamin,thetamax,thetastep,float)
        P1,P2 = self.Shoot(thcm)
        return lv.theta(P1)/deg,lv.ekin(P1),lv.theta(P2)/deg,lv.ekin(P2)

    def KinematicLine1(self,thetastep=1,thetamin=0,thetamax=180):
        ''' get kinematic line for product1
        returns [theta_lab], [Elab]
        thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        t3,e3,t4,e4=self.KinematicLines(thetastep,thetamin,thetamax)
        return t3,e3

    def KinematicLine2(self,thetastep=1,thetamin=0,thetamax=180):
        ''' get kinematic line for product2
        returns [theta_lab], [Elab]
        thetamin(,max,step): minimum, maximum, step-size of COM 
        angle in degrees. min inclusive, max exclusive
        '''
        t3,e3,t4,e4=self.KinematicLines(thetastep,thetamin,thetamax)
        return t4,e4


class TwoBodyReactionAndDecay:
    ''' Class for calculating two-body reaction, followed by decay
    '''
    def __init__(self,ebeam,n1,n2,n3,n4,d1,d2,ex4=0.,ex3=0.,whichDecays=4):
        '''
        ebeam: beam kinetic energy in MeV
        n1,n2,n3,n4: nuclear symbol (e.g., "12C") for beam,target,target-like,beam-like
        whichDecays: 3 if particle 3 decays, 4 if particle 4
        d1,d2: nuclear symbol for decay product 1,2
        ex3,ex4: excitation energy of n3,n4 in MeV
        '''
        self._reaction = TwoBodyReaction(ebeam,n1,n2,n3,n4,ex3,ex4)
        self._which = whichDecays
        if whichDecays != 3 and whichDecays != 4:
            print("WARNING: decay particle not properly specified (should be 3 or 4)!\n"
                  "Defaulting to particle 4 decay...")
            self._which = 4
        self._d1 = d1
        self._d2 = d2

    @property
    def Reaction(self):
        return self._reaction

    def ShootReaction(self,thetacm_reac,phicm_reac=0.):
        '''
        Shoot reaction portion of the process only
        Returns (P3,P4) [4-momentum of respective reaction products]
        thetacm_reac: center-of-mass theta angle of reaction in degrees
        phicm_reac: center-of-mass phi angle of reaction in degrees
        ''' 
        return self._reaction.Shoot(thetacm_reac,phicm_reac)

    def ShootDecay(self,Pr3,Pr4,thetacm_decay,phicm_decay=0.):
        '''
        Shoot decay portion of the process only
        Returns (P1,P2) [4-momentum of respective decay particles]
        Pr3(Pr4): 4-momentum of first (second) particle after reaction
        thetacm_decay: center-of-mass theta angle of decay in degrees
        phicm__decay: center-of-mass phi angle of decay in degrees
        '''
        P_i = Pr3 if self._which == 3 else Pr4
        decay = TwoBodyDecay(P_i,self._d1,self._d2)
        return decay.Shoot(thetacm_decay, phicm_decay)
    
    def Shoot(self,thetacm_reac,thetacm_decay,phicm_reac=0.,phicm_decay=0.):
        '''
        Returns (P1,P2) [4-momentum of respective decay particles]
        thetacm_reac(_decay): center-of-mass theta angle of reaction (decay) in degrees
        phicm_reac(_decay): center-of-mass phi angle of reaction (decay) in degrees
        '''
        Pr3,Pr4 = self.ShootReaction(thetacm_reac,phicm_reac) 
        return self.ShootDecay(Pr3,Pr4,thetacm_decay,phicm_decay)

    def KinematicLines(self,
                       thetastep_reac=1,thetamin_reac=0,thetamax_reac=180,
                       thetastep_decay=1,thetamin_decay=0,thetamax_decay=180):
        ''' get kinematic line for both products
        returns (theta1,ekin1,theta2,ekin2) [all lab, theta in degrees]
        thetamin(,max,step)_reac[_decay]: minimum, maximum, 
        step-size of COM reaction [decay] angle in degrees. 
        min inclusive, max exclusive
        '''
        thcm_r = arange(thetamin_reac,thetamax_reac,thetastep_reac,float)
        thcm_d = arange(thetamin_decay,thetamax_decay,thetastep_decay,float)
        P1,P2 = self.Shoot(thcm_r,thcm_d)
        return lv.theta(P1)/deg,lv.ekin(P1),lv.theta(P2)/deg,lv.ekin(P2)
    
    def KinematicLines1(self,
                        thetastep_reac=1,thetamin_reac=0,thetamax_reac=180,
                        thetastep_decay=1,thetamin_decay=0,thetamax_decay=180):
        ''' 
        get kinematic line for first decay product
        returns (theta1,ekin1) [all lab, theta in degrees]
        thetamin(,max,step)_reac[_decay]: minimum, maximum, 
        step-size of COM reaction [decay] angle in degrees. 
        min inclusive, max exclusive
        '''
        th1,e1,th2,e2 = self.KinematicLines()
        return th1,e1
    
    def KinematicLines2(self,
                        thetastep_reac=1,thetamin_reac=0,thetamax_reac=180,
                        thetastep_decay=1,thetamin_decay=0,thetamax_decay=180):
        ''' 
        get kinematic line for second decay product
        returns (theta2,ekin2) [all lab, theta in degrees]
        thetamin(,max,step)_reac[_decay]: minimum, maximum, 
        step-size of COM reaction [decay] angle in degrees. 
        min inclusive, max exclusive
        '''
        th1,e1,th2,e2 = self.KinematicLines()
        return th2,e2
    
class RandomShooter:
    def __init__(self,toShoot,angdist=None):
        '''
        toShoot: instance of class w/ Shoot method
        angdist: 2d array of differential cross section: [[angle_cm/deg], [dSigma/dOmega]]
                 angles must be evenly spaced
                 if None, shoot uniform cross section from 0->180 deg
        '''
        self._shooter = toShoot
        self._angdist_cdf = None
        if angdist is not None:
            self._angdist_cdf = empty([2,len(angdist[0])],float)
            s=0.
            for i in range(len(angdist[0])):
                s += angdist[1][i]
                self._angdist_cdf[0][i] = angdist[0][i]
                self._angdist_cdf[1][i] = s
            self._angdist_cdf[1] /= s

    def Run(self,N):
        '''
        run Shoot() method multiple times with random angles
        N: number of events
        Return depends on class of shooter:
           TwoBodyReactionAndDecay:
              Pr3,Pr4,Pd1,Pd2: reaction product 1,2,decay product 1,2 4-momentum
           All others:
              P1,P2: product 1,2 4-momentum of shooter process
        '''
        th_r = self._shoot_random_theta(N)
        ph_r = 2*pi*random.uniform(0,1,N)/deg
        if self._shooter.__class__ == TwoBodyReactionAndDecay:
            th_d = arccos(2*random.uniform(0,1,N) - 1)/deg
            ph_d = 2*pi*random.uniform(0,1,N)/deg
            Pr3,Pr4 = self._shooter.ShootReaction(th_r,ph_r)
            Pd1,Pd2 = self._shooter.ShootDecay(Pr3,Pr4,th_d,ph_d)
            return Pr3,Pr4,Pd1,Pd2
        else:
            return self._shooter.Shoot(th_r,ph_r)

    def RunKinematicLines(self,N):
        '''
        same as Run() except return the following:
        (th3,e3,th4,e4,thd1,ed1,thd2,ed3) [TwoBodyReactionAndDecay]
        (th3,e3,th4,e4) [All others]
        '''
        Prun = self.Run(N)
        rtrn = []
        for P in Prun:
            rtrn.append(lv.theta(P)/deg)
            rtrn.append(lv.ekin(P))
        return tuple(rtrn)
    
    def _shoot_random_theta(self,N):
        if self._angdist_cdf is None:
            return arccos(2*random.uniform(0,1,N) - 1)/deg
        else:
            lb = searchsorted(self._angdist_cdf[1], random.uniform(0,1,N))
            return self._angdist_cdf[0][lb]
            

                        
