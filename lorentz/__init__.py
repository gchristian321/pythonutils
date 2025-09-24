import sys
import math
import functions

METRIC = [-1,-1,-1,+1]

def contract_tuples(lhs,rhs,metric = None):
    return sum(m*l*r for m,l,r in zip(metric if metric else [1]*len(lhs),lhs,rhs))

def contract(lhs, rhs):
    return contract_tuples(lhs.components(),rhs.components(),METRIC)

def ekin2p(ekin,m):
    ''' e^2 = m^2 + p^2'''
    return math.sqrt( (ekin+m)**2 - m**2 )

def p2ekin(p,m):
    ''' e^2 = m^2 + p^2'''
    return math.sqrt(m**2 + p**2) - m

def p2e(p,m):
    ''' e^2 = m^2 + p^2'''
    return math.sqrt(m**2 + p**2)

def e2p(p,m):
    ''' e^2 = m^2 + p^2'''
    return math.sqrt(e**2 - m**2)

class FourVector(object):
    def __init__(self,x0,x1,x2,x3):
        ''' timelike is x3'''
        self._x0 = x0
        self._x1 = x1
        self._x2 = x2
        self._x3 = x3
    
    def __add__(lhs,rhs):
        return FourVector(*[sum(x) for x in zip(lhs.components(),rhs.components())])
    
    @property
    def x0(self):
        ''' spacelike x'''
        return self._x0
    
    @property
    def x1(self):
        ''' spacelike y'''
        return self._x1
    
    @property
    def x2(self):
        ''' spacelike z'''
        return self._x2
    
    @property
    def x3(self):
        ''' timelike'''
        return self._x3
    
    @property
    def eta(self):
        if abs(self.perp()) < sys.float_info.epsilon:
            return float('inf') if self.x2 >=0 else float('-inf')
        return -math.log(math.tan(self.theta()/2.))
    
    def theta(self):
        return math.atan2(self.perp(),self.x2)
    
    @property
    def phi(self):
        return math.atan2(self.x1,self.x0)
    
    def components(self):
        return (self.x0,self.x1,self.x2,self.x3)
    
    def s2(self):
        return contract(self,self)

    def s(self):
        return math.sqrt(contract(self,self))
    
    def perp2(self):
        transvers_comps = (self.x0,self.x1)
        return contract_tuples(transvers_comps,transvers_comps)
        
    def perp(self):
        return math.sqrt(self.perp2())

    def boostVector(self):
        return (self.x0/self.x3, self.x1/self.x3, self.x2/self.x3)

    def boost(self,boostVector):
        # return boosted lorentz vector
        bx=boostVector[0]
        by=boostVector[1]
        bz=boostVector[2]
        b2 = bx*bx + by*by + bz*bz
        gamma = 1.0 / math.sqrt(1.0 - b2)
        bp = bx*self.x0 + by*self.x1 + bz*self.x2
        gamma2 = (gamma - 1.0)/b2 if b2 > 0 else 0.
 
        x0p = self.x0 + gamma2*bp*bx + gamma*bx*self.x3
        x1p = self.x1 + gamma2*bp*by + gamma*by*self.x3
        x2p = self.x2 + gamma2*bp*bz + gamma*bz*self.x3
        x3p = gamma*(self.x3 + bp)
        return FourVector(x0p,x1p,x2p,x3p)
        
class FourMomentum(FourVector):
    def __add__(lhs,rhs):
        return FourMomentum(*FourVector.__add__(lhs,rhs).components())
    
    _e  = FourVector.x3
    
    _px = FourVector.x0
    
    _py = FourVector.x1

    _pz = FourVector.x2
    
    @property
    def pt(self):
        return super(FourMomentum,self).perp()
    
    def m(self):
        return super(FourMomentum,self).s()
        
    def m2(self):
        return super(FourMomentum,self).s2()
    
    def pt2(self):
        return super(FourMomentum,self).perp2()

    def p(self):
        return (self.px(),self.py(),self.pz())

    def e(self):
        return self._e

    def ekin(self):
        return self.e() - self.m()

    def boost(self,bv):
        fv = super(FourMomentum,self).boost(bv)
        return FourMomentum(fv.x0,fv.x1,fv.x2,fv.x3)

    @property
    def px(self):
        return self._px

    @property
    def py(self):
        return self._py

    @property
    def pz(self):
        return self._pz

    def set_spherical(self,m,p,theta,phi):
        self._px = p*math.sin(theta)*math.cos(phi)
        self._py = p*math.sin(theta)*math.sin(phi)
        self._pz = p*math.cos(theta)
        self._e = math.sqrt(p**2 + m**2)
            
class FourPosition(FourVector):
    def __add__(lhs,rhs):
        return FourPosition(*FourVector.__add__(lhs,rhs).components())
    
    t = FourVector.x3
    
    x = FourVector.x0
    
    y = FourVector.x1
    
    z = FourVector.x2
