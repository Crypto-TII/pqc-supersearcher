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
xmul_cost = vector([15.0, 9.0])
xisog12_cost = vector([15.0, 14.0])
xeval12_cost = vector([10.0, 4.0])
check_cost = vector([2.0, 4.0])
fp_cost = vector([3.0, 2.0])

inspect_3 = 103
inspect_5 = 215
inspected = 4 + 6 # (four 3-isogenous curves) + (six 5-isogenous curves)
max_bound = 10**8

# Modular polynomials
from miscellaneous.modular_polynomials import (
    ModularPolynomial3,
    ModularPolynomial5,
)

# Scaled modular polynomials
from miscellaneous.evaluate_scaled_modular_polynomials import (
    EvaluateScaledModularPolynomial3,
    EvaluateScaledModularPolynomial5,
)

# ----------------------------------------------------
def GetRunningTime(A, B, C, D, E, star=0.0):
    a = (A * xadd_cost).dot_product(fp_cost)
    b = (B * xmul_cost).dot_product(fp_cost)
    c = (C * xisog12_cost).dot_product(fp_cost)
    d = (D * xeval12_cost).dot_product(fp_cost)
    e = (E * check_cost).dot_product(fp_cost) + (2 * E) + (star * (inspect_3 + inspect_5) * E)
    return a + b + c + d + e

# ----------------------------------------------------
def TestPath(A, xP, xQ, xR, path, d):
    if not path:
        # This case only occurs if the input is 
        # a) a subfield curve,
        # b) 3-isogenous to subfield curve, or
        # c) 5-isogenous to subfield curve,
        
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
            
            subfield = ModularPolynomial5(x, j).roots(GF(p))
            assert(subfield)
            (j_,_) = subfield[-1]
            vprint(f'{CYELLOW}which is {CRED}5{CYELLOW}-isogenous to a Subfield Curve{CEND}, G with j(G) = {j_}')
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
    scalar = int(path[::-1], 12)
    differ = d - n
    kernel = (P + scalar * Q)
    for _ in range(0, differ, 1):
        kernel *= 12
    
    for k in range(0, n, 1):
        phi = F.isogeny(12**(n - 1 - k) * kernel)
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
        
        subfield = ModularPolynomial5(x, j).roots(GF(p))
        assert(subfield)
        (j_,_) = subfield[-1]
        vprint(f'{CYELLOW}which is {CRED}5{CYELLOW}-isogenous to a Subfield Curve{CEND}, G with j(G) = {j_}')
        return j_
    
    else:
        vprint(f'{CYELLOW}which is a Subfield Curve{CEND}')
            
    return j

# ----------------------------------------------------
def GetTorsionBasis(A: list, a: int, f: int):
    E = EllipticCurve([0, A, 0, 1, 0])
    p = 12**a * f - 1
    words = len(base_repr(p + 1, base=12)) // 2
    assert(a >= words)
    
    cofactor = 12**(a - words) * f
    
    P, Q = E.gens()
    P *= cofactor
    Q *= cofactor
    
    P_ = 6 * P
    Q_ = 6 * Q
    for _ in range(0, words - 1, 1):
        P_ *= 12
        Q_ *= 12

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
def point_tpl(xP: list, A: list):
    t0 = xP[0] - xP[1]
    t2 = t0**2
    t1 = xP[0] + xP[1]
    t3 = t1**2
    t4 = t1 + t0
    t0 = t1 - t0
    t1 = t4**2
    t1 = t1 - t3
    t1 = t1 - t2
    t5 = t3 * A[0]
    t3 = t5 * t3
    t6 = t2 * A[1]
    t2 = t2 * t6
    t3 = t2 - t3
    t2 = t5 - t6
    t1 = t2 * t1
    t2 = t3 + t1
    t2 = t2**2
    X = t2 * t4
    t1 = t3 - t1
    t1 = t1**2
    Z = t1 * t0
    return [X,Z]

# ----------------------------------------------------
def isogeny_codomain4(xP: list):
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
def isogeny_evaluate4(xQ: list, xK: list):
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
def isogeny_codomain3(xP: list):
    K1 = xP[0] - xP[1]
    t0 = K1**2
    K2 = xP[0] + xP[1]
    t1 = K2**2
    t2 = t0 + t1
    t3 = K1 + K2
    t3 = t3**2
    t3 = t3 - t2
    t2 = t1 + t3
    t3 = t3 + t0
    t4 = t3 + t0
    t4 = t4 + t4
    t4 = t1 + t4
    A24_m = t2 * t4
    t4 = t1 + t2
    t4 = t4 + t4
    t4 = t0 + t4
    A24_p = t3 * t4
    return [A24_p, A24_m], [K1, K2]

# ----------------------------------------------------
def isogeny_evaluate3(xQ: list, xK: list):
    K1, K2 = xK
    t0 = xQ[0] + xQ[1]
    t1 = xQ[0] - xQ[1]
    t0 = K1 * t0
    t1 = K2 * t1
    t2 = t0 + t1
    t0 = t1 - t0
    t2 = t2**2
    t0 = t0**2
    XQ = xQ[0] * t2
    ZQ = xQ[1] * t0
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
    elif (ell == 5):
        g1, g2 = EvaluateScaledModularPolynomial5(u, v)
        return InverseFreeGCD(g1, g2)
    else:
        print(f'\nNOT implemented for value of 𝓁 outside from [3,5]\n')
        exit(-1)

def is_subfield_curve_star(j: list):
    search_12 = is_subfield_curve(j)
    search_3 = ScaledNeighbourInFp(3, j)
    search_5 = ScaledNeighbourInFp(5, j)
    return search_12 or search_3 or search_5

# ----------------------------------------------------
def Searcher(A: list, xP: list, xQ: list, xR: list, d: int, supersearcher=False, early_stopping=False):

    # ----------------------------------------------------
    # We use counter decorator for counting function calls
    
    # Decorate xmul() with the counter() decorator
    @counter
    def xmul(xP: list, A: list):
        B = [A[0], A[0] - A[1]]
        return point_tpl(point_dbl(point_dbl(xP, B), B), A)

    # Decorate xadd() with the counter() decorator
    @counter
    def xadd(xP: list, xQ: list, xR: list):
        return point_add(xP, xQ, xR)

    # Decorate xisog12() with the counter() decorator
    @counter
    def xisog12(xP: list, A:list):
        _, K4 = isogeny_codomain4(point_tpl(xP, A))
        C, K3 = isogeny_codomain3(isogeny_evaluate4(xP, K4))
        return C, [K4, K3]

    # Decorate xeval12() with the counter() decorator
    @counter
    def xeval12(xQ: list, xK: list):
        return isogeny_evaluate3(isogeny_evaluate4(xQ, xK[0]), xK[1])

    star  = {True: 1.0, False: 0.0}[supersearcher]
    delta = {True: 1, False: 0}[supersearcher]
    check = {True: is_subfield_curve_star, False: is_subfield_curve}[supersearcher]
    label = {False: f"{CCYAN}No{CEND}", True: f"{CRED}Yes{CEND}"}
    vprint(f'\n{CYELLOW}Early Stopping{CEND}:\t{label[early_stopping]}')
    label = {True: f"{CCYAN}Activated{CEND}", False: f"{CRED}Deactivated{CEND}"}
    vprint(f'\n{CYELLOW}SuperSearcher{CEND}:\t{label[supersearcher]}')
    
    # Decorate subfield_check() with the counter() decorator
    @counter
    def subfield_check(A: list):
        B = [A[0], A[0] - A[1]]
        u, v = jInvariant(B)
        return check([u, v])
        
    # ----------------------------------------------------
    # Precomputation step
    h = d - delta
    vprint(f'Height, h:\t{h}')
    
    xP_ = deepcopy(xP)
    xQ_ = deepcopy(xQ)
    xR_ = deepcopy(xR)
    
    xP_ = deepcopy(xP)
    xQ_ = deepcopy(xQ)
    xR_ = deepcopy(xR)
    B = [A[0], A[0] - A[1]]
    for _ in range(0, delta, 1):
        xP_ = point_tpl(point_dbl(point_dbl(xP_, B), B), A)
        xQ_ = point_tpl(point_dbl(point_dbl(xQ_, B), B), A)
        xR_ = point_tpl(point_dbl(point_dbl(xR_, B), B), A)
        
    S = [(A, '', xP_, xQ_, xR_)]
    
    # Main Loop starts below
    while S:
        (Ab, b, xPb, xQb, xRb) = S.pop()
        n = len(b)
        
        if early_stopping:
            # This is only for experiments for large primes
            runtime = vector([xadd.count, xmul.count, xisog12.count, xeval12.count, subfield_check.count])
            field_ops = GetRunningTime(*runtime, star=star)
            if field_ops >= max_bound:
                return None, runtime, field_ops
        
        if subfield_check(Ab):
            runtime = vector([xadd.count, xmul.count, xisog12.count, xeval12.count, subfield_check.count])
            return b, runtime, GetRunningTime(*runtime, star=star)
        
        if n < (h - 1):
            xPb1 = xadd(xPb, xQb, xRb)     # x(P + Q)
            xPb2 = xadd(xPb1, xQb, xPb)    # x(P + [2]Q)
            xPb3 = xadd(xPb2, xQb, xPb1)   # x(P + [3]Q)
            xPb4 = xadd(xPb3, xQb, xPb2)   # x(P + [4]Q)
            xPb5 = xadd(xPb4, xQb, xPb3)   # x(P + [5]Q)
            xPb6 = xadd(xPb5, xQb, xPb4)   # x(P + [6]Q)
            xPb7 = xadd(xPb6, xQb, xPb5)   # x(P + [7]Q)
            xPb8 = xadd(xPb7, xQb, xPb6)   # x(P + [8]Q)
            xPb9 = xadd(xPb8, xQb, xPb7)   # x(P + [9]Q)
            xPb10 = xadd(xPb9, xQb, xPb8)  # x(P + [10]Q)
            xPb11 = xadd(xPb10, xQb, xPb9) # x(P + [11]Q)
            
            xQb_ = xmul(xQb, Ab)           # x([12]Q)
            xRb10 = xadd(xRb, xQb, xPb)    # x(P - [2]Q)
            xRb9 = xadd(xRb10, xQb, xRb)   # x(P - [3]Q)
            xRb8 = xadd(xRb9, xQb, xRb10)  # x(P - [4]Q)
            xRb7 = xadd(xRb8, xQb, xRb9)   # x(P - [5]Q)
            xRb6 = xadd(xRb7, xQb, xRb8)   # x(P - [6]Q)
            xRb5 = xadd(xRb6, xQb, xRb7)   # x(P - [7]Q)
            xRb4 = xadd(xRb5, xQb, xRb6)   # x(P - [8]Q)
            xRb3 = xadd(xRb4, xQb, xRb5)   # x(P - [9]Q)
            xRb2 = xadd(xRb3, xQb, xRb4)   # x(P - [10]Q)
            xRb1 = xadd(xRb2, xQb, xRb3)   # x(P - [11]Q)
            xRb0 = xadd(xRb1, xQb, xRb2)   # x(P - [12]Q)
            
            # Computing the kernel generators of the 4-isogenies
            xKb0 = deepcopy(xPb)
            xKb11 = deepcopy(xRb)
            for _ in range(0, h - n - 1, 1):
                xKb0 = xmul(xKb0, Ab)
                xKb11 = xmul(xKb11, Ab)
            # xQb determines the dual isogeny
            xKb12 = deepcopy(xQb_)
            for _ in range(0, h - n - 2, 1):
                xKb12 = xmul(xKb12, Ab)
            
            xKb1 = xadd(xKb0, xKb12, xKb11)  # Concerning x(P + Q)
            xKb2 = xadd(xKb1, xKb12, xKb0)   # Concerning x(P + [2]Q)
            xKb3 = xadd(xKb2, xKb12, xKb1)   # Concerning x(P + [3]Q)
            xKb4 = xadd(xKb3, xKb12, xKb2)   # Concerning x(P + [4]Q)
            xKb5 = xadd(xKb4, xKb12, xKb3)   # Concerning x(P + [5]Q)
            xKb6 = xadd(xKb5, xKb12, xKb4)   # Concerning x(P + [6]Q)
            xKb7 = xadd(xKb6, xKb12, xKb5)   # Concerning x(P + [7]Q)
            xKb8 = xadd(xKb7, xKb12, xKb6)   # Concerning x(P + [8]Q)
            xKb9 = xadd(xKb8, xKb12, xKb7)   # Concerning x(P + [9]Q)
            xKb10 = xadd(xKb9, xKb12, xKb8)  # Concerning x(P + [10]Q)
            xKb11 = xadd(xKb10, xKb12, xKb9) # Concerning x(P + [11]Q)
            
            # # Below two lines are for debugging
            # Bb = [Ab[0], Ab[0] - Ab[1]]
            # iteration = -1
            # for xKb in [xKb0, xKb1, xKb2, xKb3, xKb4, xKb5, xKb6, xKb7, xKb8, xKb9, xKb10, xKb11]:
            #     iteration += 1
            #     assert(not is_neutral(xKb) and not is_neutral(point_dbl(xKb, Bb)) and not is_neutral(point_dbl(point_dbl(xKb, Bb), Bb)) and is_neutral(point_tpl(point_dbl(point_dbl(xKb, Bb), Bb), Ab)))
            
            # 1st 12-isogeny
            Ab0, Kb0 = xisog12(xKb0, Ab)
            xPb0 = xeval12(xPb, Kb0)
            xQb0 = xeval12(xQb_, Kb0)
            xRb0 = xeval12(xRb0, Kb0)
            
            # 2nd 12-isogeny
            Ab1, Kb1 = xisog12(xKb1, Ab)
            xPb1 = xeval12(xPb1, Kb1)
            xQb1 = xeval12(xQb_, Kb1)
            xRb1 = xeval12(xRb1, Kb1)
            
            # 3rd 12-isogeny
            Ab2, Kb2 = xisog12(xKb2, Ab)
            xPb2 = xeval12(xPb2, Kb2)
            xQb2 = xeval12(xQb_, Kb2)
            xRb2 = xeval12(xRb2, Kb2)
            
            # 4th 12-isogeny
            Ab3, Kb3 = xisog12(xKb3, Ab)
            xPb3 = xeval12(xPb3, Kb3)
            xQb3 = xeval12(xQb_, Kb3)
            xRb3 = xeval12(xRb3, Kb3)
            
            # 5th 12-isogeny
            Ab4, Kb4 = xisog12(xKb4, Ab)
            xPb4 = xeval12(xPb4, Kb4)
            xQb4 = xeval12(xQb_, Kb4)
            xRb4 = xeval12(xRb4, Kb4)
            
            # 6th 12-isogeny
            Ab5, Kb5 = xisog12(xKb5, Ab)
            xPb5 = xeval12(xPb5, Kb5)
            xQb5 = xeval12(xQb_, Kb5)
            xRb5 = xeval12(xRb5, Kb5)
            
            # 7th 12-isogeny
            Ab6, Kb6 = xisog12(xKb6, Ab)
            xPb6 = xeval12(xPb6, Kb6)
            xQb6 = xeval12(xQb_, Kb6)
            xRb6 = xeval12(xRb6, Kb6)
            
            # 8th 12-isogeny
            Ab7, Kb7 = xisog12(xKb7, Ab)
            xPb7 = xeval12(xPb7, Kb7)
            xQb7 = xeval12(xQb_, Kb7)
            xRb7 = xeval12(xRb7, Kb7)
            
            # 9th 12-isogeny
            Ab8, Kb8 = xisog12(xKb8, Ab)
            xPb8 = xeval12(xPb8, Kb8)
            xQb8 = xeval12(xQb_, Kb8)
            xRb8 = xeval12(xRb8, Kb8)
            
            # 10th 12-isogeny
            Ab9, Kb9 = xisog12(xKb9, Ab)
            xPb9 = xeval12(xPb9, Kb9)
            xQb9 = xeval12(xQb_, Kb9)
            xRb9 = xeval12(xRb9, Kb9)
            
            # 11th 12-isogeny
            Ab10, Kb10 = xisog12(xKb10, Ab)
            xPb10 = xeval12(xPb10, Kb10)
            xQb10 = xeval12(xQb_, Kb10)
            xRb10 = xeval12(xRb10, Kb10)
            
            # 12th 12-isogeny
            Ab11, Kb11 = xisog12(xKb11, Ab)
            xPb11 = xeval12(xPb11, Kb11)
            xQb11 = xeval12(xQb_, Kb11)
            xRb11 = xeval12(xRb, Kb11)
            
            S.append((Ab11, b + 'B', xPb11, xQb11, xRb11))
            S.append((Ab10, b + 'A', xPb10, xQb10, xRb10))
            S.append((Ab9, b + '9', xPb9, xQb9, xRb9))
            S.append((Ab8, b + '8', xPb8, xQb8, xRb8))
            S.append((Ab7, b + '7', xPb7, xQb7, xRb7))
            S.append((Ab6, b + '6', xPb6, xQb6, xRb6))
            S.append((Ab5, b + '5', xPb5, xQb5, xRb5))
            S.append((Ab4, b + '4', xPb4, xQb4, xRb4))
            S.append((Ab3, b + '3', xPb3, xQb3, xRb3))
            S.append((Ab2, b + '2', xPb2, xQb2, xRb2))
            S.append((Ab1, b + '1', xPb1, xQb1, xRb1))
            S.append((Ab0, b + '0', xPb0, xQb0, xRb0))
        
        if n == (h - 1):
            xPb1 = xadd(xPb, xQb, xRb)     # x(P + Q)
            xPb2 = xadd(xPb1, xQb, xPb)    # x(P + [2]Q)
            xPb3 = xadd(xPb2, xQb, xPb1)   # x(P + [3]Q)
            xPb4 = xadd(xPb3, xQb, xPb2)   # x(P + [4]Q)
            xPb5 = xadd(xPb4, xQb, xPb3)   # x(P + [5]Q)
            xPb6 = xadd(xPb5, xQb, xPb4)   # x(P + [6]Q)
            xPb7 = xadd(xPb6, xQb, xPb5)   # x(P + [7]Q)
            xPb8 = xadd(xPb7, xQb, xPb6)   # x(P + [8]Q)
            xPb9 = xadd(xPb8, xQb, xPb7)   # x(P + [9]Q)
            xPb10 = xadd(xPb9, xQb, xPb8)  # x(P + [10]Q)
            
            # # Below two lines are for debugging
            # Bb = [Ab[0], Ab[0] - Ab[1]]
            # iteration = -1
            # for xKb in [xPb, xPb1, xPb2, xPb3, xPb4, xPb5, xPb6, xPb7, xPb8, xPb9, xPb10, xRb]:
            #     iteration += 1
            #     assert(not is_neutral(xKb) and not is_neutral(point_dbl(xKb, Bb)) and not is_neutral(point_dbl(point_dbl(xKb, Bb), Bb)) and is_neutral(point_tpl(point_dbl(point_dbl(xKb, Bb), Bb), Ab)))
            
            # 1st 12-isogeny
            Ab0, _ = xisog12(xPb, Ab)
            
            # 2nd 12-isogeny
            Ab1, _ = xisog12(xPb1, Ab)
            
            # 3rd 12-isogeny
            Ab2, _ = xisog12(xPb2, Ab)
            
            # 4th 12-isogeny
            Ab3, _ = xisog12(xPb3, Ab)
            
            # 5th 12-isogeny
            Ab4, _ = xisog12(xPb4, Ab)
            
            # 6th 12-isogeny
            Ab5, _ = xisog12(xPb5, Ab)
            
            # 7th 12-isogeny
            Ab6, _ = xisog12(xPb6, Ab)
            
            # 8th 12-isogeny
            Ab7, _ = xisog12(xPb7, Ab)
            
            # 9th 12-isogeny
            Ab8, _ = xisog12(xPb8, Ab)
            
            # 10th 12-isogeny
            Ab9, _ = xisog12(xPb9, Ab)
            
            # 11th 12-isogeny
            Ab10, _ = xisog12(xPb10, Ab)
            
            # 12th 12-isogeny
            Ab11, _ = xisog12(xRb, Ab)
            
            S.append((Ab11, b + 'B', None, None, None))
            S.append((Ab10, b + 'A', None, None, None))
            S.append((Ab9, b + '9', None, None, None))
            S.append((Ab8, b + '8', None, None, None))
            S.append((Ab7, b + '7', None, None, None))
            S.append((Ab6, b + '6', None, None, None))
            S.append((Ab5, b + '5', None, None, None))
            S.append((Ab4, b + '4', None, None, None))
            S.append((Ab3, b + '3', None, None, None))
            S.append((Ab2, b + '2', None, None, None))
            S.append((Ab1, b + '1', None, None, None))
            S.append((Ab0, b + '0', None, None, None))

    runtime = vector([xadd.count, xmul.count, xisog12.count, xeval12.count, subfield_check.count])
    return None, runtime, GetRunningTime(*runtime, star=star)
