from numpy import array, append
import matplotlib.path as mpltPath

class Cut2d:
    '''
    Class to facilitate the use of "graphical cuts" in data analysis.
    Selects points from a set of x, y arrays that fall within a
    user-defined polygon. For ROOT users, it's similar to TCutG.
    
    Example usage:
    c = Cut2d((0,0)(0,1),(1,1),(1,0))
    c.is_inside(0.5,0.5)
    >>> True
    c.is_inside(1.5,0.5)
    >>> False
    c.is_inside(array([0.5,1.5]),array([0.5,0.5]))
    >>> array([True,False])
    
    It is also possible to use the () operator instead
    if is_inside:
    c(1.5,0.5)
    >>> True
    c(array([0.5,1.5]),array([0.5,0.5]))
    >>> array([True,False])    
    '''
    x_ = None
    y_ = None
    def __init__(self,points=None):
        '''
    Constructor
    points: Array of (x,y) points defining the polygon. Not closed
    Example: points=((0,0),(0,1),(1,1),(1,0)) defines a square with the
    lower-left corner at x=0, y=0 and the upper right corner at x=1, y=1.
        '''
        if points is not None:
            self.set_points(points)
    def set_points(self,points):
        '''
    Re-sets polygon points.
    points: same argument as constructor
        '''
        self.x_ = array([])
        self.y_ = array([])
        for pp in points:
            self.x_ = append(self.x_, pp[0])
            self.y_ = append(self.y_, pp[1])
        self.x_ = append(self.x_, points[0][0])
        self.y_ = append(self.y_, points[0][1])
    def add_point(self,point):
        '''
    Add an additional point to the polygon.
    point: (x,y) point to add
        '''
        self.x_ = append(self.x_[:-1], point[0])
        self.y_ = append(self.y_[:-1], point[0])
        self.x_ = append(self.x_, self.x_[0])
        self.y_ = append(self.y_, self.y_[0])
    def xpoints(self):
        '''
    Returns array of x-axis points in the polygon
        '''
        return self.x_
    def ypoints(self):
        '''
    Returns array of y-axis points in the polygon
        '''
        return self.y_
    def is_inside(self,xp,yp):
        '''
    Check if a set of xpoints, ypoints is within the polygon
        '''
        polygon = array([self.x_,self.y_]).T
        path = mpltPath.Path(polygon)
        if hasattr(xp,'__len__') and hasattr(yp,'__len__'):
            return path.contains_points(array([xp,yp]).T)
        elif (not hasattr(xp,'__len__')) and (not hasattr(yp,'__len__')):
            return path.contains_point(array([xp,yp]))
        else:
            print("Error(Cut2d::is_inside): xp, yp must both be either arrays or scalars!")
            raise TypeError
    def __call__(self,xp,yp):
        '''
        () operator form of is_inside - checks is xp, yp is inside the polygon
        '''
        return self.is_inside(xp,yp)
