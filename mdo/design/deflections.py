import numpy as np
from scipy.optimize import minimize_scalar


w = 10 #lb/in
L = 24*12.0 #in
P1 = 30000.0 #lb
P2 = 50000.0 #lb
E = 29000000.0 #psi
I = 375.0 #in4
a = L/3.0 #in
b = L - a #in
d = L/4.0 #in
c = L - d #in

def M(x):
    """Compute the bending moment at position x for a simply supported girder.

    Evaluates the moment diagram for a beam with uniform load w and two
    concentrated loads P1 and P2 located at distances a and d from the left
    support, respectively. The result is negated so that scipy minimization
    finds the maximum positive moment.

    Args:
        x: Position along the beam span in inches.

    Returns:
        Negated bending moment at x in lb-in (negated for use with minimize_scalar).
    """
    return -(w*L*x/2.0 - 0.5*w*x**2 + P1*a - P1*a*x/L + P2*d*x/L)
resM = minimize_scalar(M, bounds = (a, c), method = 'bounded')
maxm = -np.round(M(resM.x))

def delta(x):
    """Compute the elastic deflection at position x for a simply supported girder.

    Superimposes the deflection contributions from a uniform load w and two
    concentrated loads P1 and P2 using closed-form beam deflection formulas.
    The result is negated so that scipy minimization finds the maximum
    downward deflection.

    Args:
        x: Position along the beam span in inches.

    Returns:
        Negated deflection at x in inches (negated for use with minimize_scalar).
    """
    return -((-w*L*x**3 /12 + w*x**4/24 + w*L**3*x/24)/(E*I) + P1*a*(L-x)*(2.0*L*x - x**2 - a**2)/(6*E*I*L) + P2*d*x*(L**2 - d**2 - x**2)/(6*E*I*L))
resD = minimize_scalar(delta, bounds = (0, L), method = 'bounded')
maxd = -np.around(delta(resD.x), 4)

print(resM,'\n\n\n',resD)

# Two span girder static scheme