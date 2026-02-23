import collections
from mdo.config.config import Config
from mdo.io.utility import Utility

def compute_cost(features, sec_info):
    """Compute the total cost of a composite beam design.

    Sums the material cost of rolled steel (by cross-sectional area and length),
    the cost of shear studs, and the camber fabrication cost. Camber cost uses a
    two-tier schedule: lower cost for camber up to 1 in, higher cost above 1 in.

    Args:
        features: Tuple of (section, action, camber, L, n_single_studs,
            n_double_studs) describing the beam design.
        sec_info: Dict of section property dicts keyed by section name.

    Returns:
        Total cost in dollars for the composite beam design.
    """
    section, action, camber, L, n_single_studs, n_double_studs = features
    # cost of steel = $0.40/lb
    # weight in lb per in3 of steel = 0.2836
    Csteel = sec_info[section]['A'] * L * 0.2836 * 0.40
    Cstuds = (n_single_studs + n_double_studs) * 2.50
    Ccamber = 0.0
    if camber >= 0.25 and camber <= 1.0:
        Ccamber = 65.0
    elif camber > 1.0:
        Ccamber = 75.0
    return Csteel + Cstuds + Ccamber

def is_feasible(section, sec_info, action, camber, wcuf, wcf, wu, wll, L, Beff, E, Fy, fpc, Yc, Ac, Wc, Rp, Asa, Fu):
    """Check if a composite beam design satisfies AISC 360 strength and serviceability limits.

    Evaluates construction-stage flexural strength (bare steel), shear capacity,
    composite flexural strength (full or partial composite action), and live-load
    deflection. For full composite action, double-row studs are added when
    single-row capacity is insufficient. For semi-composite (partial) action, all
    feasible single-stud counts are returned.

    Args:
        section: Section name string (e.g. 'W21X50').
        sec_info: Dict of section properties keyed by section name.
        action: 'full' for full composite or 'semi' for partial composite.
        camber: Camber in inches applied to the bare steel beam.
        wcuf: Unfactored construction load in lb/in.
        wcf: Factored construction load in lb/in.
        wu: Factored design load in lb/in (post-construction).
        wll: Unfactored live load in lb/in.
        L: Beam span in inches.
        Beff: Effective slab width in inches.
        E: Modulus of elasticity in psi.
        Fy: Steel yield stress in psi.
        fpc: Concrete compressive strength in psi.
        Yc: Total slab thickness in inches.
        Ac: Concrete area in in^2.
        Wc: Unit weight of concrete in pcf.
        Rp: Stud position reduction factor per AISC 360.
        Asa: Cross-sectional area of one shear stud in in^2.
        Fu: Ultimate tensile strength of shear stud in psi.

    Returns:
        Tuple of (feasible, solutions) where feasible is a bool and solutions
        is a list of design tuples (section, action, camber, L, n_single_studs,
        n_double_studs) or None if infeasible.
    """

    As = sec_info[section]['A']
    Av = sec_info[section]['Av']
    d = sec_info[section]['d']
    Is = sec_info[section]['Ix']
    bf = sec_info[section]['bf']
    tf = sec_info[section]['tf']
    tw = sec_info[section]['tw']
    phi = 0.9

    #check ultimate and service conditions during construction
    Mu_c = wcf * L**2 / 8.0 #lb-in
    Zx_c = Mu_c / (phi * Fy) #in3
    Ix_c = 5 * wcuf * L**4/(384.0 * E * (L/360.0 + camber)) #in4
    if sec_info[section]['Zx'] < Zx_c or Is < Ix_c:
        return False, None

    Vu = max(wcf, wu) * L / 2.0
    if phi * 0.6 * Av * Fy < Vu:
        return False, None

    Mu = wu * L**2 / 8.0 #lb-in
    Tmax = As * Fy
    Cmax = 0.85 * fpc * Ac
    stud_spacing = 12.0 #in
    Ns = int(np.floor(L / (2.0 * stud_spacing))) # number of single studs each half beam can fit (/2 for each half beam)
    Qn_single = min(0.5 * Asa * (3 * (Wc)**1.5 * 3.0**0.5)**0.5 * 1000.0, 1.0 * Rp * Asa * Fu) #lbs
    Qn_double = min(0.5 * Asa * (3 * (Wc)**1.5 * 3.0**0.5)**0.5 * 1000.0, 0.85 * Rp * Asa * Fu) #lbs

    if action == 'full':
        Qtotal_singles = Ns * Qn_single
        if Qtotal_singles < Tmax:
            Nd = int(np.ceil((Tmax - Ns * Qn_single) / (2.0 * Qn_double - Qn_single)))
            Qtotal = 2 * Nd * Qn_double + (Ns - Nd) * Qn_single
        a = min(Tmax, Cmax) / (0.85 * fpc * Beff)
        d1 = Yc - a / 2.0
        Mn = phi * As * Fy * (d / 2.0 + Yc - a / 2.0) #lb-in
        if Mn < Mu:
            return False, None

        Yena = (As * d / 2.0 + (Qtotal / Fy) * (d + d1)) / (As + Qtotal / Fy)
        Ilb = Is + As * (Yena - d / 2.0)**2 + (Qtotal / Fy) * (d + d1 - Yena)**2
        It = 0.6 * Ilb + 0.4 * Is
        d_ll = (5.0 * wll * L**4) / (384 * E * It)
        if d_ll > L/360.0:
            return False, None
        return True, [(section, action, camber, L, Ns*2, Nd*2)]

    else:
        feasible_solutions = []
        for i in range(1, Ns + 1):
            Qtotal = i * Qn_single
            a = Qtotal / (0.85 * fpc * Beff)
            d1 = Yc - a / 2.0
            Cs = (Tmax - Qtotal) / 2.0
            d4 = (Cs - bf * tf * Fy) / (tw * Fy) #depth of web in compression
            d2 = (bf * tf * Fy * tf / 2.0 + tw * d4 * Fy * (tf * d4 / 2.0)) / Cs
            Mn = phi * Qtotal * (Yc - a / 2.0 + d2) + phi * As * Fy * (d / 2.0 - d2)
            if Mn < Mu:
                continue

            Yena = (As * d / 2.0 + (Qtotal / Fy) * (d + d1)) / (As + Qtotal / Fy)
            Ilb = Is + As * (Yena - d / 2.0)**2 + (Qtotal / Fy) * (d + d1 - Yena)**2
            It = 0.6 * Ilb + 0.4 * Is
            d_ll = (5.0 * wll * L**4) / (384.0 * E * It)
            if d_ll < L/360.0:
                feasible_solutions.append((section, action, camber, L, i * 2, 0))
        if len(feasible_solutions) == 0:
            return False, None
        else:
            return True, feasible_solutions

config = Config()
utility = Utility()
structure = utility.loadStructure(config)
sec_info = structure.sec_info
all_costs = collections.defaultdict(float)
wcuf = 724.6 / 12.0 #lb/in unfactored loads during construction
wcf = 1455.3 / 12.0 #lb/in factored loads during construction
wu = 1783.8 / 12.0 #lb/in factored loads after construction
wll = 571.5 / 12.0 #lb/in
L = 32 * 12.0 #in
Yc = 6.5 #in
wr = 2.0 #in height of steel deck
Beff = 96.0 #in
Fy = 50.0 * 1000 #psi
E = 29000.0 * 1000 #psi
Wc = 145.0 #psf
Fu = 65.0 * 1000 #psi
Asa = 0.442 #in2
Rp = 0.75
fpc = 3.0 * 1000 #psi
Ac = Yc * Beff #in2 - subtract wr from Yc when the deck is perpendicular to the beam

sections = sec_info['W']
actions = ['full', 'semi']
cambers = [0.0, 0.25, 0.50, 0.75, 1.0, 1.25, 1.50, 1.75, 2.0]
best_cost = float('inf')
cheapest_design = None
for section in sections:
    for camber in cambers:
        for action in actions:   
            feasible, solutions = is_feasible(section, sec_info['W'], action, camber, wcuf, wcf, wu, wll, L, Beff, E, Fy, fpc, Yc, Ac, Wc, Rp, Asa, Fu)
            if feasible:
                for solution in solutions:
                    new_cost = compute_cost(solution, sec_info['W'])
                    all_costs[solution] = new_cost
                    if new_cost < best_cost:
                        best_cost = new_cost
                        cheapest_design = (solution, best_cost)