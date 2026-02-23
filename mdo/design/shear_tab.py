import numpy as np
from scipy.optimize import minimize_scalar


def findICR(l_0, Xg, Yg, Ru, e):
    """Find the instantaneous center of rotation (ICR) for an eccentrically loaded bolt group.

    Implements the ICR iterative method per AISC Steel Construction Manual for
    evaluating the capacity of bolt groups subject to in-plane eccentricity. Each
    bolt's deformation is proportional to its distance from the trial ICR, and
    the bolt force-deformation relationship uses the exponential model
    R = Ru * (1 - exp(-10*Delta))^0.55.

    Args:
        l_0: Trial horizontal distance from the bolt group centroid to the ICR.
        Xg: Array of bolt x-coordinates relative to the group centroid.
        Yg: Array of bolt y-coordinates relative to the group centroid.
        Ru: Ultimate shear strength of a single bolt in kips.
        e: Eccentricity of the applied load from the bolt group centroid in inches.

    Returns:
        Tuple of (error, Ry_tot) where error is the moment equilibrium residual
        (penalized to 1e20 if negative) and Ry_tot is the total vertical bolt
        group resistance in kips.
    """
    Ir = np.sqrt((Xg + l_0)**2 + Yg**2)
    Ir_max = np.max(Ir)
    Delta = 0.34 * Ir/Ir_max
    R = Ru * (1.0 - np.exp(-10*Delta))**0.55
    M = Ir * R
    Ry = R * (l_0 + Xg)/Ir
    Rx = R * (l_0 + Yg)/Ir
    M_tot = sum(M)
    Ry_tot = sum(Ry)

    error = M_tot - Ry_tot * (e + l_0)
    if error < 0:
        error = 1e20
    return error, Ry_tot

def designShearTab(Xg, Yg, e, Vu):
    """Design a shear tab connection by solving for the ICR location.

    Uses bounded scalar optimization to find the ICR position that satisfies
    moment equilibrium for the bolt group. The optimal ICR minimizes the
    equilibrium residual returned by findICR().

    Args:
        Xg: Array of bolt x-coordinates relative to the group centroid.
        Yg: Array of bolt y-coordinates relative to the group centroid.
        e: Eccentricity of the applied shear from the bolt group centroid in inches.
        Vu: Factored shear demand in kips.
    """
    Ru = Vu  # bolt ultimate capacity
    def error(l_0):
        return findICR(l_0, Xg, Yg, Ru, e)[0]
    solution = minimize_scalar(error, bounds = (0, 2*max(Xg)), method = 'bounded')
    return findICR(solution.x, Xg, Yg, Ru, e)

def generateBoltCombinations():
    """Generate all bolt pattern combinations for a given max number of rows and columns.

    Builds bolt groups of increasing size from 1 bolt up to NX * NY bolts,
    computing the centroid-relative x and y coordinates for each pattern.
    Bolts are arranged on a regular grid with the specified row spacing.

    Returns:
        Tuple of (Xg, Yg) where each is a list of arrays. Xg[i] and Yg[i]
        contain the centroid-relative coordinates for a bolt group of size i+1.
    """
    row_space = 3
    hole_d = 0
    NX = 2
    NY = 3
    Xg = []
    Yg = []
    n_max = NX * NY
    
    for i in range(1, n_max + 1):
        X = np.array([np.array([int(j/NY)*(hole_d + row_space), -(j%NY*(hole_d + row_space))]) for j in range(i)])
        xg, yg = np.average(X[:,0]), np.average(X[:,1])
        Xg.append(X[:,0] - xg)
        Yg.append(X[:,1] - yg)

    return Xg, Yg

