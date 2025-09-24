import sys
from scipy.constants import c as c_light
from numpy import array, sqrt, log, tan, arctan2, sin, cos


def FourVector(x0,x1,x2,x3):
    return array([x0,x1,x2,x3],float)

def FourMomentum(px,py,pz,e):
    return FourVector(px,py,pz,e)

def ekin2p(ekin,m):
    ''' e^2 = m^2 + p^2'''
    return sqrt( (ekin+m)**2 - m**2 )

def ekin2beta(ekin,m):
    return ekin2p(ekin,m) / m

def ekin2vel(ekin,m,unit='cm/ns'):
    if   unit == "m/s":
        scl = 1
    elif unit == "cm/ns":
        scl = 1e-7
    elif unit == "mm/ns":
        scl = 1e-6
    else:
        scl = 1e-7
        print("Error: valid units are \"cm/ns\", \"mm/ns\", \"m/s\"; returning \"cm/ns\"")
    return ekin2beta(ekin,m) * c_light * scl

def p2ekin(p,m):
    ''' e^2 = m^2 + p^2'''
    return sqrt(m**2 + p**2) - m

def beta2ekin(beta,m):
    return p2ekin(beta * m, m)
    
def vel2ekin(vel,m,unit='cm/ns'):
    if   unit == "m/s":
        scl = 1
    elif unit == "cm/ns":
        scl = 1e-7
    elif unit == "mm/ns":
        scl = 1e-6
    else:
        scl = 1e-7
        print("Error: valid units are \"cm/ns\", \"mm/ns\", \"m/s\"; returning \"cm/ns\"")
    beta_ = vel / (c_light * scl)
    return beta2ekin(beta_,m)

def p2e(p,m):
    ''' e^2 = m^2 + p^2'''
    return sqrt(m**2 + p**2)

def e2p(e,m):
    ''' e^2 = m^2 + p^2'''
    return sqrt(e**2 - m**2)

def x0(lv):
    ''' spacelike x'''
    return lv[0]
    
def x1(lv):
    ''' spacelike y'''
    return lv[1]

def x2(lv):
    ''' spacelike z'''
    return lv[2]
    
def x3(lv):
    ''' timelike'''
    return lv[3]
    
# def eta(lv):
#     if abs(perp(lv)) < sys.float_info.epsilon:
#         return float('inf') if lv[2] >=0 else float('-inf')
#     return -log(tan(theta(lv)/2.))
    
def theta(lv):
    return arctan2(perp(lv),lv[2])
    
def phi(lv):
    return arctan2(lv[1],lv[0])
          
def perp2(lv):
    return lv[0]**2 + lv[1]**2
        
def perp(lv):
    return sqrt(perp2(lv))

def boostVector(lv):
    return (lv[0]/lv[3], lv[1]/lv[3], lv[2]/lv[3])

def boost(lv,boostVector):
    # return boosted lorentz vector
    bx=boostVector[0]
    by=boostVector[1]
    bz=boostVector[2]
    b2 = bx*bx + by*by + bz*bz
    gamma = 1.0 / sqrt(1.0 - b2)
    bp = bx*lv[0] + by*lv[1] + bz*lv[2]
    gamma2 = (b2>0) * ((gamma - 1.0)/b2)
    #gamma2 = (gamma - 1.0)/b2 if b2 > 0 else 0.
    
    x0p = lv[0] + gamma2*bp*bx + gamma*bx*lv[3]
    x1p = lv[1] + gamma2*bp*by + gamma*by*lv[3]
    x2p = lv[2] + gamma2*bp*bz + gamma*bz*lv[3]
    x3p = gamma*(lv[3] + bp)
    return array([x0p,x1p,x2p,x3p],float)        
    
def pt(lv):
    return perp(lv)

def s(lv):
    return m(lv)

def s2(lv):
    return m2(lv)

def m(lv):
    return sqrt(m2(lv))
        
def m2(lv):
    ''' e^2 = p^2 + m^2'''
    return e2(lv) - p2(lv)
    
def pt2(lv):
    return perp2(lv)

def p(lv):
    return array([px(lv),py(lv),pz(lv)],float)

def p2(lv):
    return lv[0]**2 + lv[1]**2 + lv[2]**2

def pmag(lv):
    return sqrt(p2(lv))

def e(lv):
    return lv[3]

def e2(lv):
    return lv[3]**2

def ekin(lv):
    return e(lv) - m(lv)

def px(lv):
    return lv[0]

def py(lv):
    return lv[1]

def pz(lv):
    return lv[2]

def set_spherical(lv,m,p,theta,phi):
    lv[0] = p*sin(theta)*cos(phi)
    lv[1] = p*sin(theta)*sin(phi)
    lv[2] = p*cos(theta)
    lv[3] = sqrt(p**2 + m**2)
            
def t(lv):
    return lv[3]

def x(lv):
    return lv[0]

def y(lv):
    return lv[1]

def z(lv):
    return lv[2]

def beta(lv):
    return pmag(lv)/m(lv)

def vel(lv,unit="cm/ns"):
    if   unit == "m/s":
        scl = 1
    elif unit == "cm/ns":
        scl = 1e-7
    elif unit == "mm/ns":
        scl = 1e-6
    else:
        scl = 1e-7
        print("Error: valid units are \"cm/ns\", \"mm/ns\", \"m/s\"; returning \"cm/ns\"")
    return beta * c_light * scl

def gamma(lv):
    return 1 / sqrt(1 - beta(lv)**2)

def brho(lv, q):
    scl = 0.00333564095
    return scl*pmag(lv)/q

def mdm_hp(lv, q):
    return brho(lv,q)*1e6/(1.034*160)

    
    
