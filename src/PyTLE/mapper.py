import numpy as np


class mapper:
    def __init__(self, range1, range2, range1_period=None, range2_period=None):
        self.range1 = range1
        self.range2 = range2
        self.range1_period = range1_period
        self.range2_period = range2_period

    def forward(self, X):
        if self.range1_period:
            X = X % self.range1_period
        return np.interp(X, self.range1, self.range2)

    def backward(self, X):
        if self.range2_period:
            X = X % self.range2_period
        return np.interp(X, self.range2, self.range1)

# =====================================================================================================
if __name__ == "__main__":
    incl = mapper( [0,180], [0,1] )
    def print_incl( val ):
        print('Inclination test forward  for {}   : {}'.format( val, incl.forward(val) ) )
        print('Inclination test backward for {}   : {}'.format( val, incl.backward( incl.forward(val) ) ) )
    for v in [0,90,180,181,270] : print_incl(v)

    anom = mapper( [0,360], [0,1], range1_period=360, range2_period=1)
    def print_anom( val ):
        print('Anom test forward  for {}   : {}'.format( val, anom.forward(val) ) )
        print('Anom test backward for {}   : {}'.format( val, anom.backward( anom.forward(val)  ) ))
    
    print()
    for v in [0,90,180,181,270,360,390] : print_anom(v)
