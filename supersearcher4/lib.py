#!/usr/bin/sage -python
# -*- coding: utf8 -*-

import sys
sys.path.append('..')

from numpy import base_repr

from copy import deepcopy
from miscellaneous.utils import (
    CCYAN,
    CYELLOW,
    CRED,
    CEND,
    counter,
    vprint,
    InverseFreeGCD,
)

# SageMath imports
from sage.all import (
    EllipticCurve,
    PolynomialRing,
    vector,
    GF,
)

xadd_cost = vector([4.0, 2.0])
xdbl_cost = vector([4.0, 2.0])
xisog4_cost = vector([0.0, 4.0])
xeval4_cost = vector([6.0, 2.0])
check_cost = vector([2.0, 4.0])
fp_cost = vector([3.0, 2.0])

inspect_3 = 103
inspect_7 = 351
inspected = 4 + 8 # (four 3-isogenous curves) + (eight 7-isogenous curves)
max_bound = 10**8

# Modular polynomials
from miscellaneous.modular_polynomials import (
    ModularPolynomial3,
    ModularPolynomial7,
)

# Scaled modular polynomials
from miscellaneous.evaluate_scaled_modular_polynomials import (
    EvaluateScaledModularPolynomial3,
    EvaluateScaledModularPolynomial7,
)

# ----------------------------------------------------
def GetRunningTime(A, B, C, D, E, star=0.0):
    a = (A * xadd_cost).dot_product(fp_cost)
    b = (B * xdbl_cost).dot_product(fp_cost)
    c = (C * xisog4_cost).dot_product(fp_cost)
    d = (D * xeval4_cost).dot_product(fp_cost)
    e = (E * check_cost).dot_product(fp_cost) + (2 * E) + (star * (inspect_3 + inspect_7) * E)
    return a + b + c + d + e

# ----------------------------------------------------
def TestPath(A, xP, xQ, xR, path, d):
    if not path:
        # This case only occurs if the input is 
        # a) a subfield curve,
        # b) 3-isogenous to subfield curve, or
        # c) 7-isogenous to subfield curve
        
        j = EllipticCurve([0, A, 0, 1, 0]).j_invariant()
        p = j.parent().characteristic()
        Rx = PolynomialRing(j.parent(), name="x")
        x = Rx.gens()[0]
        
        if not j in GF(p):
            subfield = ModularPolynomial3(x, j).roots(GF(p))
            if subfield:
                (j_,_) = subfield[-1]
                vprint(f'{CYELLOW}which is {CRED}3{CYELLOW}-isogenous to a Subfield Curve{CEND}, G with j(G) = {j_}')
                return j_
            
            subfield = ModularPolynomial7(x, j).roots(GF(p))
            assert(subfield)
            (j_,_) = subfield[-1]
            vprint(f'{CYELLOW}which is {CRED}7{CYELLOW}-isogenous to a Subfield Curve{CEND}, G with j(G) = {j_}')
            return j_
            
        else:
            vprint(f'{CYELLOW}which is a Subfield Curve{CEND}')
            return j
    
    # We use sagemath for verifying path
    F = EllipticCurve([0, A, 0, 1, 0])
    P = F.lift_x(xP[0] / xP[1])
    Q = F.lift_x(xQ[0] / xQ[1])
    
    t = xR[0]/xR[1]
    if (P - Q).xy()[0] != t:
        Q *= -1
    
    assert((P - Q).xy()[0] == t)
    
    n = len(path)
    scalar = int(path[::-1], 4)
    differ = d - n
    kernel = (P + scalar * Q)
    for _ in range(0, differ, 1):
        kernel *= 4
    
    for k in range(0, n, 1):
        phi = F.isogeny(2**(n - 1 - k) * kernel)
        F = phi.codomain()
        kernel = phi(kernel)
    
    B2 = F.a2()
    B1 = F.a4()
    B0 = F.a6()
    j = F.j_invariant()
    vprint(f'\n{CYELLOW}Final Elliptic Curve{CEND},\tF: y² = x³ + ({B2})x² + ({B1})x + {B0} with j(F) = {j}')
    
    p = j.parent().characteristic()
    Rx = PolynomialRing(j.parent(), name="x")
    x = Rx.gens()[0]
    
    if not j in GF(p):
        subfield = ModularPolynomial3(x, j).roots(GF(p))
        if subfield:
            (j_,_) = subfield[-1]
            vprint(f'{CYELLOW}which is {CRED}3{CYELLOW}-isogenous to a Subfield Curve{CEND}, G with j(G) = {j_}')
            return j_
        
        subfield = ModularPolynomial7(x, j).roots(GF(p))
        assert(subfield)
        (j_,_) = subfield[-1]
        vprint(f'{CYELLOW}which is {CRED}7{CYELLOW}-isogenous to a Subfield Curve{CEND}, G with j(G) = {j_}')
        return j_
        
    else:
        vprint(f'{CYELLOW}which is a Subfield Curve{CEND}')
            
    return j

# ----------------------------------------------------
def GetTorsionBasis(A: list, a: int, f: int):
    E = EllipticCurve([0, A, 0, 1, 0])
    p = 2**a * f - 1
    words = len(base_repr(p + 1, base=4)) // 2
    bits = 2 * words
    assert(a >= bits)
    
    cofactor = 2**(a - bits) * f
    
    P, Q = E.gens()
    P *= cofactor
    Q *= cofactor
    
    P_ = 1 * P
    Q_ = 1 * Q
    for _ in range(0, bits - 1, 1):
        P_ *= 2
        Q_ *= 2

    assert(P_ and (not 2 * P_))
    assert(Q_ and (not 2 * Q_))
    
    R_ = P_ + Q_
    T = E([0,0])
    if P_ == T:
        P, Q = Q, P
    if R_ == T:
        assert(P_ != T)
        Q += P
    
    xP = [P.xy()[0], 1]
    xQ = [Q.xy()[0], 1]
    xR = [(P - Q).xy()[0], 1]
    
    vprint(f'Basis generator,\txP: {xP}')
    vprint(f'Basis generator,\txQ: {xQ}')
    vprint(f'Difference point,\txR: {xR}')
    return xP, xQ, xR


# ----------------------------------------------------
def point_dbl(xP: list, A: list):
    t_0 = (xP[0] - xP[1])
    t_0 **= 2
    Z = (A[1] * t_0)
    t_1 = (xP[0] + xP[1])
    t_1 **= 2
    X = (Z * t_1)
    t_1 -= t_0
    Z += (A[0] * t_1)
    Z *= t_1
    return [X, Z]

# ----------------------------------------------------
def point_add(xP: list, xQ: list, xR: list):
    a = (xP[0] + xP[1])
    b = (xP[0] - xP[1])
    b *= (xQ[0] + xQ[1])
    a *= (xQ[0] - xQ[1])
    c = (a + b)
    a -= b
    c **= 2
    c *= xR[1]
    a **= 2
    a *= xR[0]
    return [c, a]

# ----------------------------------------------------
def isogeny_codomain(xP: list):
    K2 = xP[0] - xP[1]
    K3 = xP[0] + xP[1]
    K1 = xP[1]**2
    K1 = K1 + K1
    C24 = K1**2
    K1 = K1 + K1
    A24 = xP[0]**2
    A24 = A24 + A24
    A24 = A24**2
    return [A24, C24], [K1, K2, K3]

# ----------------------------------------------------
def isogeny_evaluate(xQ: list, xK: list):
    K1, K2, K3 = xK
    t0 = xQ[0] + xQ[1]
    t1 = xQ[0] - xQ[1]
    XQ = t0 * K2
    ZQ = t1 * K3
    t0 = t0 * t1
    t0 = t0 * K1
    t1 = XQ + ZQ
    ZQ = XQ - ZQ
    t1 = t1**2
    ZQ = ZQ**2
    XQ = t0 + t1
    t0 = ZQ - t0
    XQ = XQ * t1
    ZQ = ZQ * t0
    return [XQ, ZQ]

# ----------------------------------------------------
def jInvariant(A: list):
    A4_squared = (A[0] + A[0])      # (2 × A₂₄)
    A4_squared -= A[1]              # (2 × A₂₄) - C₂₄
    A4_squared += A4_squared        # 4×A = 2[(2 × A₂₄) - C₂₄]

    A4_squared = (A4_squared ** 2)  # (A')²
    C4_squared = (A[1] ** 2)        # (C')²
    t = (C4_squared + C4_squared)   # 2 × [(C')²]

    num = (C4_squared + t)          # 3 × [(C')²]
    num = (A4_squared - num)        # (A')² - 3 × [(C')²]
    s = (num ** 2)                  # { (A')² - 3 × [(C')²] }²
    num *= s                        # { (A')² - 3 × [(C')²] }³

    C4_squared = (C4_squared ** 2)  # (C')^4
    den = (t + t)                   # 4 × [(C')²]
    den = (A4_squared - den)        # (A')² - 4 × [(C')²]
    den *= C4_squared               # {(A')² - 4 × [(C')²] } × [(C')^4]

    num += num  #   2*num
    num += num  #   4*num
    num += num  #   8*num
    num += num  #  16*num
    num += num  #  32*num
    num += num  #  64*num
    num += num  # 128*num
    num += num  # 256*num
    
    return num, den

# ----------------------------------------------------
def is_subfield_curve(j: list):
    num, den = j
    [a, b] = num.list()
    [c, d] = den.list()
    return (a*d) == (b*c)

# ----------------------------------------------------
def is_neutral(xP):
    return xP[1] == 0
    
# ----------------------------------------------------
def ScaledNeighbourInFp(ell: int, j: list):
    u, v = j
    if (ell == 3):
        g1, g2 = EvaluateScaledModularPolynomial3(u, v)
        return InverseFreeGCD(g1, g2)
    elif (ell == 7):
        g1, g2 = EvaluateScaledModularPolynomial7(u, v)
        return InverseFreeGCD(g1, g2)
    else:
        print(f'\nNOT implemented for value of 𝓁 outside from [3,7]\n')
        exit(-1)

def is_subfield_curve_star(j: list):
    search_4 = is_subfield_curve(j)
    search_3 = ScaledNeighbourInFp(3, j)
    search_7 = ScaledNeighbourInFp(7, j)
    return search_4 or search_3 or search_7

# ----------------------------------------------------
def Searcher(A: list, xP: list, xQ: list, xR: list, d: int, supersearcher=False, early_stopping=False):

    # ----------------------------------------------------
    # We use counter decorator for counting function calls
    
    # Decorate xdbl() with the counter() decorator
    @counter
    def xdbl(xP: list, A: list):
        return point_dbl(xP, A)

    # Decorate xadd() with the counter() decorator
    @counter
    def xadd(xP: list, xQ: list, xR: list):
        return point_add(xP, xQ, xR)

    # Decorate xisog4() with the counter() decorator
    @counter
    def xisog4(xP: list):
        return isogeny_codomain(xP)

    # Decorate xeval4() with the counter() decorator
    @counter
    def xeval4(xQ: list, xK: list):
        return isogeny_evaluate(xQ, xK)

    star  = {True: 1.0, False: 0.0}[supersearcher]
    delta = {True: 2, False: 0}[supersearcher]
    check = {True: is_subfield_curve_star, False: is_subfield_curve}[supersearcher]
    label = {False: f"{CCYAN}No{CEND}", True: f"{CRED}Yes{CEND}"}
    vprint(f'\n{CYELLOW}Early Stopping{CEND}:\t{label[early_stopping]}')
    label = {True: f"{CCYAN}Activated{CEND}", False: f"{CRED}Deactivated{CEND}"}
    vprint(f'\n{CYELLOW}SuperSearcher{CEND}:\t{label[supersearcher]}')
    
    # Decorate subfield_check() with the counter() decorator
    @counter
    def subfield_check(A: list):
        u, v = jInvariant(A)
        return check([u, v])
        
    # ----------------------------------------------------
    # Precomputation step
    h = (d - delta)
    vprint(f'Height, h:\t{h}')
    
    xP_ = deepcopy(xP)
    xQ_ = deepcopy(xQ)
    xR_ = deepcopy(xR)        
    for _ in range(0, delta, 1):
        xP_ = point_dbl(xP_, A)
        xP_ = point_dbl(xP_, A)
        xQ_ = point_dbl(xQ_, A)
        xQ_ = point_dbl(xQ_, A)
        xR_ = point_dbl(xR_, A)
        xR_ = point_dbl(xR_, A)
        
    S = [(A, '', xP_, xQ_, xR_)]
    
    # Main Loop starts below
    while S:
        (Ab, b, xPb, xQb, xRb) = S.pop()
        n = len(b)
        
        if early_stopping:
            # This is only for experiments for large primes
            runtime = vector([xadd.count, xdbl.count, xisog4.count, xeval4.count, subfield_check.count])
            field_ops = GetRunningTime(*runtime, star=star)
            if field_ops >= max_bound:
                return None, runtime, field_ops
            
        if subfield_check(Ab):
            runtime = vector([xadd.count, xdbl.count, xisog4.count, xeval4.count, subfield_check.count])
            return b, runtime, GetRunningTime(*runtime, star=star)
        
        if n < (h - 1):
            xPb1 = xadd(xPb, xQb, xRb)   # x(P + Q)
            xPb2 = xadd(xPb1, xQb, xPb)  # x(P + [2]Q)
            xPb3 = xadd(xPb2, xQb, xPb1) # x(P + [3]Q)
            xQb_ = xdbl(xQb, Ab)         # x([2]Q)
            xQb_ = xdbl(xQb_, Ab)        # x([4]Q)
            xRb2 = xadd(xRb, xQb, xPb)   # x(P - [2]Q)
            xRb1 = xadd(xRb2, xQb, xRb)  # x(P - [3]Q)
            xRb0 = xadd(xRb1, xQb, xRb2) # x(P - [4]Q)
            
            # Computing the kernel generators of the 4-isogenies
            xKb0 = deepcopy(xPb)
            xKb3 = deepcopy(xRb)
            for _ in range(0, h - n - 1, 1):
                xKb0 = xdbl(xKb0, Ab)
                xKb0 = xdbl(xKb0, Ab)
                xKb3 = xdbl(xKb3, Ab)
                xKb3 = xdbl(xKb3, Ab)
            # xQb determines the dual isogeny
            xKb4 = deepcopy(xQb_)
            for _ in range(0, h - n - 2, 1):
                xKb4 = xdbl(xKb4, Ab)
                xKb4 = xdbl(xKb4, Ab)
            
            xKb1 = xadd(xKb0, xKb4, xKb3)   # Concerning x(P + Q)
            xKb2 = xadd(xKb1, xKb4, xKb0)   # Concerning x(P + [2]Q)
            
            # # Below two lines are for debugging
            # assert(not is_neutral(xKb0) and not is_neutral(point_dbl(xKb0, Ab)) and is_neutral(point_dbl(point_dbl(xKb0, Ab), Ab)))
            # assert(not is_neutral(xKb1) and not is_neutral(point_dbl(xKb1, Ab)) and is_neutral(point_dbl(point_dbl(xKb1, Ab), Ab)))
            # assert(not is_neutral(xKb2) and not is_neutral(point_dbl(xKb2, Ab)) and is_neutral(point_dbl(point_dbl(xKb2, Ab), Ab)))
            # assert(not is_neutral(xKb3) and not is_neutral(point_dbl(xKb3, Ab)) and is_neutral(point_dbl(point_dbl(xKb3, Ab), Ab)))
            
            # 1st 4-isogeny
            Ab0, Kb0 = xisog4(xKb0)
            xPb0 = xeval4(xPb, Kb0)
            xQb0 = xeval4(xQb_, Kb0)
            xRb0 = xeval4(xRb0, Kb0)
            
            # 2nd 4-isogeny
            Ab1, Kb1 = xisog4(xKb1)
            xPb1 = xeval4(xPb1, Kb1)
            xQb1 = xeval4(xQb_, Kb1)
            xRb1 = xeval4(xRb1, Kb1)
            
            # 3rd 4-isogeny
            Ab2, Kb2 = xisog4(xKb2)
            xPb2 = xeval4(xPb2, Kb2)
            xQb2 = xeval4(xQb_, Kb2)
            xRb2 = xeval4(xRb2, Kb2)
            
            # 4th 4-isogeny
            Ab3, Kb3 = xisog4(xKb3)
            xPb3 = xeval4(xPb3, Kb3)
            xQb3 = xeval4(xQb_, Kb3)
            xRb3 = xeval4(xRb, Kb3)
            
            S.append((Ab3, b + '3', xPb3, xQb3, xRb3))
            S.append((Ab2, b + '2', xPb2, xQb2, xRb2))
            S.append((Ab1, b + '1', xPb1, xQb1, xRb1))
            S.append((Ab0, b + '0', xPb0, xQb0, xRb0))
        
        if n == (h - 1):
            xPb1 = xadd(xPb, xQb, xRb)   # x(P + Q)
            xPb2 = xadd(xPb1, xQb, xPb)  # x(P + [2]Q)
            
            # # Below two lines are for debugging
            # assert(not is_neutral(xPb) and not is_neutral(point_dbl(xPb, Ab)) and is_neutral(point_dbl(point_dbl(xPb, Ab), Ab)))
            # assert(not is_neutral(xPb1) and not is_neutral(point_dbl(xPb1, Ab)) and is_neutral(point_dbl(point_dbl(xPb1, Ab), Ab)))
            # assert(not is_neutral(xPb2) and not is_neutral(point_dbl(xPb2, Ab)) and is_neutral(point_dbl(point_dbl(xPb2, Ab), Ab)))
            # assert(not is_neutral(xRb) and not is_neutral(point_dbl(xRb, Ab)) and is_neutral(point_dbl(point_dbl(xRb, Ab), Ab)))
            
            # 1st 4-isogeny
            Ab0, _ = xisog4(xPb)
            
            # 2nd 4-isogeny
            Ab1, _ = xisog4(xPb1)
            
            # 3rd 4-isogeny
            Ab2, _ = xisog4(xPb2)
            
            # 4th 4-isogeny
            Ab3, _ = xisog4(xRb)
            
            S.append((Ab3, b + '3', None, None, None))
            S.append((Ab2, b + '2', None, None, None))
            S.append((Ab1, b + '1', None, None, None))
            S.append((Ab0, b + '0', None, None, None))

    runtime = vector([xadd.count, xdbl.count, xisog4.count, xeval4.count, subfield_check.count])
    return None, runtime, GetRunningTime(*runtime, star=star)
