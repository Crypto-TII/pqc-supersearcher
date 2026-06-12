# SageMath imports
from sage.all import (
    PolynomialRing,
    vector,
    GF,
    ZZ,
)

# Scaled modular polynomials
from miscellaneous.scaled_modular_polynomials import (
    ScaledModularPolynomial2,
    ScaledModularPolynomial3,
    ScaledModularPolynomial5,
    ScaledModularPolynomial7,
    ScaledModularPolynomial11,
    ScaledModularPolynomial13,
)

# ----------------------------------------------------
def EvaluateScaledModularPolynomial2(u, v):
    p = u.base_ring().characteristic()
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]
    
    d_ell = 3
    u_list, v_list = [], []
    u_list.append(u)
    v_list.append(v)
    for _ in range(1, d_ell, 1):
        u_list.append(u_list[-1] * u)
        v_list.append(v_list[-1] * v)
    
    t = v_list[-1].conjugate()
    u_list = u_list[::-1]
    z = [t * u_list[0],             # t⋅u³
         t * u_list[1] * v_list[0], # t⋅u²⋅v
         t * u_list[2] * v_list[1], # t⋅u ⋅v²
         t * v_list[2]              # t⋅   v³
        ]
    
    coefficients = [
        z[3], # Coefficient concerning x³
        z[1], # Coefficient concerning x²
        z[2], # Coefficient concerning x²
        z[3], # Coefficient concerning x²
        z[1], # Coefficient concerning x
        z[2], # Coefficient concerning x
        z[3], # Coefficient concerning x
        z[0], # Coefficient concerning 1
        z[1], # Coefficient concerning 1
        z[2], # Coefficient concerning 1
        z[3]  # Coefficient concerning 1
    ]
    
    coefficients_re = vector(Fp, [c[0] for c in coefficients])
    coefficients_im = vector(Fp, [c[1] for c in coefficients])
    assert(not coefficients_im[0])
    
    scaled_modpoly_2 = ScaledModularPolynomial2(Fp, vector)
    g1_star = scaled_modpoly_2.pairwise_product(coefficients_re)
    g2_star = scaled_modpoly_2.pairwise_product(coefficients_im)
    
    def ToPolynomial(c):
        c = Rx([
            sum(c[7:]),
            sum(c[4:7]),
            sum(c[1:4]),
            c[0],
        ])
        return c
    
    g1_star = ToPolynomial(g1_star)
    g2_star = ToPolynomial(g2_star)
    
    # vprint('\nEvaluateScaledModularPolynomial(𝓁=3)')
    # vprint(f'g*₁:\t{g1_star}')
    # vprint(f'g*₂:\t{g2_star}\n')
    return g1_star, g2_star

# ----------------------------------------------------
def EvaluateScaledModularPolynomial3(u, v):
    p = u.base_ring().characteristic()
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]
    
    d_ell = 4
    u_list, v_list = [], []
    u_list.append(u)
    v_list.append(v)
    for _ in range(1, d_ell, 1):
        u_list.append(u_list[-1] * u)
        v_list.append(v_list[-1] * v)
    
    t = v_list[-1].conjugate()
    u_list = u_list[::-1]
    z = [t * u_list[0],             # t⋅u⁴
         t * u_list[1] * v_list[0], # t⋅u³⋅v
         t * u_list[2] * v_list[1], # t⋅u²⋅v²
         t * u_list[3] * v_list[2], # t⋅u ⋅v³
         t * v_list[3]              # t⋅   v⁴
        ]
    
    coefficients = [
        z[4], # Coefficient concerning x⁴
        z[1], # Coefficient concerning x³
        z[2], # Coefficient concerning x³
        z[3], # Coefficient concerning x³
        z[4], # Coefficient concerning x³
        z[1], # Coefficient concerning x²
        z[2], # Coefficient concerning x²
        z[3], # Coefficient concerning x²
        z[4], # Coefficient concerning x²
        z[1], # Coefficient concerning x
        z[2], # Coefficient concerning x
        z[3], # Coefficient concerning x
        z[4], # Coefficient concerning x
        z[0], # Coefficient concerning 1
        z[1], # Coefficient concerning 1
        z[2], # Coefficient concerning 1
        z[3]  # Coefficient concerning 1
    ]
    
    coefficients_re = vector(Fp, [c[0] for c in coefficients])
    coefficients_im = vector(Fp, [c[1] for c in coefficients])
    assert(not coefficients_im[0])
    
    scaled_modpoly_3 = ScaledModularPolynomial3(Fp, vector)
    g1_star = scaled_modpoly_3.pairwise_product(coefficients_re)
    g2_star = scaled_modpoly_3.pairwise_product(coefficients_im)
    
    def ToPolynomial(c):
        c = Rx([
            sum(c[13:]),
            sum(c[9:13]),
            sum(c[5:9]),
            sum(c[1:5]),
            c[0],
        ])
        return c
    
    g1_star = ToPolynomial(g1_star)
    g2_star = ToPolynomial(g2_star)
    
    # vprint('\nEvaluateScaledModularPolynomial(𝓁=3)')
    # vprint(f'g*₁:\t{g1_star}')
    # vprint(f'g*₂:\t{g2_star}\n')
    return g1_star, g2_star

# ----------------------------------------------------
def EvaluateScaledModularPolynomial5(u, v):
    p = u.base_ring().characteristic()
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]
    
    d_ell = 6
    u_list, v_list = [], []
    u_list.append(u)
    v_list.append(v)
    for _ in range(1, d_ell, 1):
        u_list.append(u_list[-1] * u)
        v_list.append(v_list[-1] * v)
    
    t = v_list[-1].conjugate()
    u_list = u_list[::-1]
    z = [t * u_list[0],             # t⋅u⁶
         t * u_list[1] * v_list[0], # t⋅u⁵⋅v
         t * u_list[2] * v_list[1], # t⋅u⁴⋅v²
         t * u_list[3] * v_list[2], # t⋅u³⋅v³
         t * u_list[4] * v_list[3], # t⋅u²⋅v⁴
         t * u_list[5] * v_list[4], # t⋅u ⋅v⁵
         t * v_list[5]              # t⋅   v⁶
        ]
    
    coefficients = [
        z[6], # Coefficient concerning x⁶
        z[1], # Coefficient concerning x⁵
        z[2], # Coefficient concerning x⁵
        z[3], # Coefficient concerning x⁵
        z[4], # Coefficient concerning x⁵
        z[5], # Coefficient concerning x⁵
        z[6], # Coefficient concerning x⁵
        z[1], # Coefficient concerning x⁴
        z[2], # Coefficient concerning x⁴
        z[3], # Coefficient concerning x⁴
        z[4], # Coefficient concerning x⁴
        z[5], # Coefficient concerning x⁴
        z[6], # Coefficient concerning x⁴
        z[1], # Coefficient concerning x³
        z[2], # Coefficient concerning x³
        z[3], # Coefficient concerning x³
        z[4], # Coefficient concerning x³
        z[5], # Coefficient concerning x³
        z[6], # Coefficient concerning x³
        z[1], # Coefficient concerning x²
        z[2], # Coefficient concerning x²
        z[3], # Coefficient concerning x²
        z[4], # Coefficient concerning x²
        z[5], # Coefficient concerning x²
        z[6], # Coefficient concerning x²
        z[1], # Coefficient concerning x
        z[2], # Coefficient concerning x
        z[3], # Coefficient concerning x
        z[4], # Coefficient concerning x
        z[5], # Coefficient concerning x
        z[6], # Coefficient concerning x
        z[0], # Coefficient concerning 1
        z[1], # Coefficient concerning 1
        z[2], # Coefficient concerning 1
        z[3], # Coefficient concerning 1
        z[4], # Coefficient concerning 1
        z[5], # Coefficient concerning 1
        z[6]  # Coefficient concerning 1
    ]
    
    coefficients_re = vector(Fp, [c[0] for c in coefficients])
    coefficients_im = vector(Fp, [c[1] for c in coefficients])
    assert(not coefficients_im[0])
    
    scaled_modpoly_5 = ScaledModularPolynomial5(Fp, vector)
    g1_star = scaled_modpoly_5.pairwise_product(coefficients_re)
    g2_star = scaled_modpoly_5.pairwise_product(coefficients_im)
    
    def ToPolynomial(c):
        c = Rx([
            sum(c[31:]),
            sum(c[25:31]),
            sum(c[19:25]),
            sum(c[13:19]),
            sum(c[7:13]),
            sum(c[1:7]),
            c[0],
        ])
        return c
    
    g1_star = ToPolynomial(g1_star)
    g2_star = ToPolynomial(g2_star)
    
    # vprint('\nEvaluateScaledModularPolynomial(𝓁=5)')
    # vprint(f'g*₁:\t{g1_star}')
    # vprint(f'g*₂:\t{g2_star}\n')
    return g1_star, g2_star

# ----------------------------------------------------
def EvaluateScaledModularPolynomial7(u, v):
    p = u.base_ring().characteristic()
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]
    
    d_ell = 8
    u_list, v_list = [], []
    u_list.append(u)
    v_list.append(v)
    for _ in range(1, d_ell, 1):
        u_list.append(u_list[-1] * u)
        v_list.append(v_list[-1] * v)
    
    t = v_list[-1].conjugate()
    u_list = u_list[::-1]
    z = [t * u_list[0],             # t⋅u⁸
         t * u_list[1] * v_list[0], # t⋅u⁷⋅v
         t * u_list[2] * v_list[1], # t⋅u⁶⋅v²
         t * u_list[3] * v_list[2], # t⋅u⁵⋅v³
         t * u_list[4] * v_list[3], # t⋅u⁴⋅v⁴
         t * u_list[5] * v_list[4], # t⋅u³⋅v⁵
         t * u_list[6] * v_list[5], # t⋅u²⋅v⁶
         t * u_list[7] * v_list[6], # t⋅u ⋅v⁷
         t * v_list[7]              # t⋅   v⁸
        ]
    
    coefficients = [
        z[8], # Coefficient concerning x⁸
        z[1], # Coefficient concerning x⁷
        z[2], # Coefficient concerning x⁷
        z[3], # Coefficient concerning x⁷
        z[4], # Coefficient concerning x⁷
        z[5], # Coefficient concerning x⁷
        z[6], # Coefficient concerning x⁷
        z[7], # Coefficient concerning x⁷
        z[8], # Coefficient concerning x⁷
        z[1], # Coefficient concerning x⁶
        z[2], # Coefficient concerning x⁶
        z[3], # Coefficient concerning x⁶
        z[4], # Coefficient concerning x⁶
        z[5], # Coefficient concerning x⁶
        z[6], # Coefficient concerning x⁶
        z[7], # Coefficient concerning x⁶
        z[8], # Coefficient concerning x⁶
        z[1], # Coefficient concerning x⁵
        z[2], # Coefficient concerning x⁵
        z[3], # Coefficient concerning x⁵
        z[4], # Coefficient concerning x⁵
        z[5], # Coefficient concerning x⁵
        z[6], # Coefficient concerning x⁵
        z[7], # Coefficient concerning x⁵
        z[8], # Coefficient concerning x⁵
        z[1], # Coefficient concerning x⁴
        z[2], # Coefficient concerning x⁴
        z[3], # Coefficient concerning x⁴
        z[4], # Coefficient concerning x⁴
        z[5], # Coefficient concerning x⁴
        z[6], # Coefficient concerning x⁴
        z[7], # Coefficient concerning x⁴
        z[8], # Coefficient concerning x⁴
        z[1], # Coefficient concerning x³
        z[2], # Coefficient concerning x³
        z[3], # Coefficient concerning x³
        z[4], # Coefficient concerning x³
        z[5], # Coefficient concerning x³
        z[6], # Coefficient concerning x³
        z[7], # Coefficient concerning x³
        z[8], # Coefficient concerning x³
        z[1], # Coefficient concerning x²
        z[2], # Coefficient concerning x²
        z[3], # Coefficient concerning x²
        z[4], # Coefficient concerning x²
        z[5], # Coefficient concerning x²
        z[6], # Coefficient concerning x²
        z[7], # Coefficient concerning x²
        z[8], # Coefficient concerning x²
        z[1], # Coefficient concerning x
        z[2], # Coefficient concerning x
        z[3], # Coefficient concerning x
        z[4], # Coefficient concerning x
        z[5], # Coefficient concerning x
        z[6], # Coefficient concerning x
        z[7], # Coefficient concerning x
        z[0], # Coefficient concerning 1
        z[1], # Coefficient concerning 1
        z[2], # Coefficient concerning 1
        z[3], # Coefficient concerning 1
        z[4], # Coefficient concerning 1
        z[5], # Coefficient concerning 1
        z[6]  # Coefficient concerning 1
        ]
    
    coefficients_re = vector(Fp, [c[0] for c in coefficients])
    coefficients_im = vector(Fp, [c[1] for c in coefficients])
    assert(not coefficients_im[0])
    
    scaled_modpoly_7 = ScaledModularPolynomial7(Fp, vector)
    g1_star = scaled_modpoly_7.pairwise_product(coefficients_re)
    g2_star = scaled_modpoly_7.pairwise_product(coefficients_im)
    
    def ToPolynomial(c):
        c = Rx([
            sum(c[56:]),
            sum(c[49:56]),
            sum(c[41:49]),
            sum(c[33:41]),
            sum(c[25:33]),
            sum(c[17:25]),
            sum(c[9:17]),
            sum(c[1:9]),
            c[0],
        ])
        return c
    
    g1_star = ToPolynomial(g1_star)
    g2_star = ToPolynomial(g2_star)
    
    
    # vprint('\nEvaluateScaledModularPolynomial(𝓁=7)')
    # vprint(f'g*₁:\t{g1_star}')
    # vprint(f'g*₂:\t{g2_star}\n')
    return g1_star, g2_star

# ----------------------------------------------------
def EvaluateScaledModularPolynomial11(u, v):
    p = u.base_ring().characteristic()
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]
    
    d_ell = 12
    u_list, v_list = [], []
    u_list.append(u)
    v_list.append(v)
    for _ in range(1, d_ell, 1):
        u_list.append(u_list[-1] * u)
        v_list.append(v_list[-1] * v)
    
    t = v_list[-1].conjugate()
    u_list = u_list[::-1]
    z = [t * u_list[0],               # t⋅u¹²
         t * u_list[1] * v_list[0],   # t⋅u¹¹⋅v
         t * u_list[2] * v_list[1],   # t⋅u¹⁰⋅v²
         t * u_list[3] * v_list[2],   # t⋅u⁹ ⋅v³
         t * u_list[4] * v_list[3],   # t⋅u⁸ ⋅v⁴
         t * u_list[5] * v_list[4],   # t⋅u⁷ ⋅v⁵
         t * u_list[6] * v_list[5],   # t⋅u⁶ ⋅v⁶
         t * u_list[7] * v_list[6],   # t⋅u⁵ ⋅v⁷
         t * u_list[8] * v_list[7],   # t⋅u⁴ ⋅v⁸
         t * u_list[9] * v_list[8],   # t⋅u³ ⋅v⁹
         t * u_list[10] * v_list[9],  # t⋅u² ⋅v¹⁰
         t * u_list[11] * v_list[10], # t⋅u  ⋅v¹¹
         t * v_list[11]               # t⋅    v¹²
        ]
    
    coefficients = [
        z[12], # Coefficient concerning x¹²
        z[1],  # Coefficient concerning x¹¹
        z[2],  # Coefficient concerning x¹¹
        z[3],  # Coefficient concerning x¹¹
        z[4],  # Coefficient concerning x¹¹
        z[5],  # Coefficient concerning x¹¹
        z[6],  # Coefficient concerning x¹¹
        z[7],  # Coefficient concerning x¹¹
        z[8],  # Coefficient concerning x¹¹
        z[9],  # Coefficient concerning x¹¹
        z[10], # Coefficient concerning x¹¹
        z[11], # Coefficient concerning x¹¹
        z[12], # Coefficient concerning x¹¹
        z[1],  # Coefficient concerning x¹⁰
        z[2],  # Coefficient concerning x¹⁰
        z[3],  # Coefficient concerning x¹⁰
        z[4],  # Coefficient concerning x¹⁰
        z[5],  # Coefficient concerning x¹⁰
        z[6],  # Coefficient concerning x¹⁰
        z[7],  # Coefficient concerning x¹⁰
        z[8],  # Coefficient concerning x¹⁰
        z[9],  # Coefficient concerning x¹⁰
        z[10], # Coefficient concerning x¹⁰
        z[11], # Coefficient concerning x¹⁰
        z[12], # Coefficient concerning x¹⁰
        z[1],  # Coefficient concerning x⁹
        z[2],  # Coefficient concerning x⁹
        z[3],  # Coefficient concerning x⁹
        z[4],  # Coefficient concerning x⁹
        z[5],  # Coefficient concerning x⁹
        z[6],  # Coefficient concerning x⁹
        z[7],  # Coefficient concerning x⁹
        z[8],  # Coefficient concerning x⁹
        z[9],  # Coefficient concerning x⁹
        z[10], # Coefficient concerning x⁹
        z[11], # Coefficient concerning x⁹
        z[12], # Coefficient concerning x⁹
        z[1],  # Coefficient concerning x⁸
        z[2],  # Coefficient concerning x⁸
        z[3],  # Coefficient concerning x⁸
        z[4],  # Coefficient concerning x⁸
        z[5],  # Coefficient concerning x⁸
        z[6],  # Coefficient concerning x⁸
        z[7],  # Coefficient concerning x⁸
        z[8],  # Coefficient concerning x⁸
        z[9],  # Coefficient concerning x⁸
        z[10], # Coefficient concerning x⁸
        z[11], # Coefficient concerning x⁸
        z[12], # Coefficient concerning x⁸
        z[1],  # Coefficient concerning x⁷
        z[2],  # Coefficient concerning x⁷
        z[3],  # Coefficient concerning x⁷
        z[4],  # Coefficient concerning x⁷
        z[5],  # Coefficient concerning x⁷
        z[6],  # Coefficient concerning x⁷
        z[7],  # Coefficient concerning x⁷
        z[8],  # Coefficient concerning x⁷
        z[9],  # Coefficient concerning x⁷
        z[10], # Coefficient concerning x⁷
        z[11], # Coefficient concerning x⁷
        z[12], # Coefficient concerning x⁷
        z[1],  # Coefficient concerning x⁶
        z[2],  # Coefficient concerning x⁶
        z[3],  # Coefficient concerning x⁶
        z[4],  # Coefficient concerning x⁶
        z[5],  # Coefficient concerning x⁶
        z[6],  # Coefficient concerning x⁶
        z[7],  # Coefficient concerning x⁶
        z[8],  # Coefficient concerning x⁶
        z[9],  # Coefficient concerning x⁶
        z[10], # Coefficient concerning x⁶
        z[11], # Coefficient concerning x⁶
        z[12], # Coefficient concerning x⁶
        z[1],  # Coefficient concerning x⁵
        z[2],  # Coefficient concerning x⁵
        z[3],  # Coefficient concerning x⁵
        z[4],  # Coefficient concerning x⁵
        z[5],  # Coefficient concerning x⁵
        z[6],  # Coefficient concerning x⁵
        z[7],  # Coefficient concerning x⁵
        z[8],  # Coefficient concerning x⁵
        z[9],  # Coefficient concerning x⁵
        z[10], # Coefficient concerning x⁵
        z[11], # Coefficient concerning x⁵
        z[12], # Coefficient concerning x⁵
        z[1],  # Coefficient concerning x⁴
        z[2],  # Coefficient concerning x⁴
        z[3],  # Coefficient concerning x⁴
        z[4],  # Coefficient concerning x⁴
        z[5],  # Coefficient concerning x⁴
        z[6],  # Coefficient concerning x⁴
        z[7],  # Coefficient concerning x⁴
        z[8],  # Coefficient concerning x⁴
        z[9],  # Coefficient concerning x⁴
        z[10], # Coefficient concerning x⁴
        z[11], # Coefficient concerning x⁴
        z[12], # Coefficient concerning x⁴
        z[1],  # Coefficient concerning x³
        z[2],  # Coefficient concerning x³
        z[3],  # Coefficient concerning x³
        z[4],  # Coefficient concerning x³
        z[5],  # Coefficient concerning x³
        z[6],  # Coefficient concerning x³
        z[7],  # Coefficient concerning x³
        z[8],  # Coefficient concerning x³
        z[9],  # Coefficient concerning x³
        z[10], # Coefficient concerning x³
        z[11], # Coefficient concerning x³
        z[12], # Coefficient concerning x³
        z[1],  # Coefficient concerning x²
        z[2],  # Coefficient concerning x²
        z[3],  # Coefficient concerning x²
        z[4],  # Coefficient concerning x²
        z[5],  # Coefficient concerning x²
        z[6],  # Coefficient concerning x²
        z[7],  # Coefficient concerning x²
        z[8],  # Coefficient concerning x²
        z[9],  # Coefficient concerning x²
        z[10], # Coefficient concerning x²
        z[11], # Coefficient concerning x²
        z[12], # Coefficient concerning x²
        z[1],  # Coefficient concerning x
        z[2],  # Coefficient concerning x
        z[3],  # Coefficient concerning x
        z[4],  # Coefficient concerning x
        z[5],  # Coefficient concerning x
        z[6],  # Coefficient concerning x
        z[7],  # Coefficient concerning x
        z[8],  # Coefficient concerning x
        z[9],  # Coefficient concerning x
        z[10], # Coefficient concerning x
        z[11], # Coefficient concerning x
        z[12], # Coefficient concerning x
        z[0],  # Coefficient concerning 1
        z[1],  # Coefficient concerning 1
        z[2],  # Coefficient concerning 1
        z[3],  # Coefficient concerning 1
        z[4],  # Coefficient concerning 1
        z[5],  # Coefficient concerning 1
        z[6],  # Coefficient concerning 1
        z[7],  # Coefficient concerning 1
        z[8],  # Coefficient concerning 1
        z[9],  # Coefficient concerning 1
        z[10], # Coefficient concerning 1
        z[11], # Coefficient concerning 1
        z[12]  # Coefficient concerning 1
        ]
    
    coefficients_re = vector(Fp, [c[0] for c in coefficients])
    coefficients_im = vector(Fp, [c[1] for c in coefficients])
    assert(not coefficients_im[0])
    
    scaled_modpoly_11 = ScaledModularPolynomial11(Fp, vector)
    g1_star = scaled_modpoly_11.pairwise_product(coefficients_re)
    g2_star = scaled_modpoly_11.pairwise_product(coefficients_im)
    
    def ToPolynomial(c):
        c = Rx([
            sum(c[133:]),
            sum(c[121:133]),
            sum(c[109:121]),
            sum(c[97:109]),
            sum(c[85:97]),
            sum(c[73:85]),
            sum(c[61:73]),
            sum(c[49:61]),
            sum(c[37:49]),
            sum(c[25:37]),
            sum(c[13:25]),
            sum(c[1:13]),
            c[0],
        ])
        return c
    
    g1_star = ToPolynomial(g1_star)
    g2_star = ToPolynomial(g2_star)
    
    
    # vprint('\nEvaluateScaledModularPolynomial(𝓁=7)')
    # vprint(f'g*₁:\t{g1_star}')
    # vprint(f'g*₂:\t{g2_star}\n')
    return g1_star, g2_star

# ----------------------------------------------------
def EvaluateScaledModularPolynomial13(u, v):
    p = u.base_ring().characteristic()
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]
    
    d_ell = 14
    u_list, v_list = [], []
    u_list.append(u)
    v_list.append(v)
    for _ in range(1, d_ell, 1):
        u_list.append(u_list[-1] * u)
        v_list.append(v_list[-1] * v)
    
    t = v_list[-1].conjugate()
    u_list = u_list[::-1]
    z = [t * u_list[0],               # t⋅u¹⁴
         t * u_list[1] * v_list[0],   # t⋅u¹³⋅v
         t * u_list[2] * v_list[1],   # t⋅u¹²⋅v²
         t * u_list[3] * v_list[2],   # t⋅u¹¹⋅v³
         t * u_list[4] * v_list[3],   # t⋅u¹⁰⋅v⁴
         t * u_list[5] * v_list[4],   # t⋅u⁹ ⋅v⁵
         t * u_list[6] * v_list[5],   # t⋅u⁸ ⋅v⁶
         t * u_list[7] * v_list[6],   # t⋅u⁷ ⋅v⁷
         t * u_list[8] * v_list[7],   # t⋅u⁶ ⋅v⁸
         t * u_list[9] * v_list[8],   # t⋅u⁵ ⋅v⁹
         t * u_list[10] * v_list[9],  # t⋅u⁴ ⋅v¹⁰
         t * u_list[11] * v_list[10], # t⋅u³ ⋅v¹¹
         t * u_list[12] * v_list[11], # t⋅u² ⋅v¹²
         t * u_list[13] * v_list[12], # t⋅u  ⋅v¹³
         t * v_list[13]               # t⋅    v¹⁴
        ]
    
    coefficients = [
        z[14], # Coefficient concerning x¹⁴
        z[1],  # Coefficient concerning x¹³
        z[2],  # Coefficient concerning x¹³
        z[3],  # Coefficient concerning x¹³
        z[4],  # Coefficient concerning x¹³
        z[5],  # Coefficient concerning x¹³
        z[6],  # Coefficient concerning x¹³
        z[7],  # Coefficient concerning x¹³
        z[8],  # Coefficient concerning x¹³
        z[9],  # Coefficient concerning x¹³
        z[10], # Coefficient concerning x¹³
        z[11], # Coefficient concerning x¹³
        z[12], # Coefficient concerning x¹³
        z[13], # Coefficient concerning x¹³
        z[14], # Coefficient concerning x¹³
        z[1],  # Coefficient concerning x¹²
        z[2],  # Coefficient concerning x¹²
        z[3],  # Coefficient concerning x¹²
        z[4],  # Coefficient concerning x¹²
        z[5],  # Coefficient concerning x¹²
        z[6],  # Coefficient concerning x¹²
        z[7],  # Coefficient concerning x¹²
        z[8],  # Coefficient concerning x¹²
        z[9],  # Coefficient concerning x¹²
        z[10], # Coefficient concerning x¹²
        z[11], # Coefficient concerning x¹²
        z[12], # Coefficient concerning x¹²
        z[13], # Coefficient concerning x¹²
        z[14], # Coefficient concerning x¹²
        z[1],  # Coefficient concerning x¹¹
        z[2],  # Coefficient concerning x¹¹
        z[3],  # Coefficient concerning x¹¹
        z[4],  # Coefficient concerning x¹¹
        z[5],  # Coefficient concerning x¹¹
        z[6],  # Coefficient concerning x¹¹
        z[7],  # Coefficient concerning x¹¹
        z[8],  # Coefficient concerning x¹¹
        z[9],  # Coefficient concerning x¹¹
        z[10], # Coefficient concerning x¹¹
        z[11], # Coefficient concerning x¹¹
        z[12], # Coefficient concerning x¹¹
        z[13], # Coefficient concerning x¹¹
        z[14], # Coefficient concerning x¹¹
        z[1],  # Coefficient concerning x¹⁰
        z[2],  # Coefficient concerning x¹⁰
        z[3],  # Coefficient concerning x¹⁰
        z[4],  # Coefficient concerning x¹⁰
        z[5],  # Coefficient concerning x¹⁰
        z[6],  # Coefficient concerning x¹⁰
        z[7],  # Coefficient concerning x¹⁰
        z[8],  # Coefficient concerning x¹⁰
        z[9],  # Coefficient concerning x¹⁰
        z[10], # Coefficient concerning x¹⁰
        z[11], # Coefficient concerning x¹⁰
        z[12], # Coefficient concerning x¹⁰
        z[13], # Coefficient concerning x¹⁰
        z[14], # Coefficient concerning x¹⁰
        z[1],  # Coefficient concerning x⁹
        z[2],  # Coefficient concerning x⁹
        z[3],  # Coefficient concerning x⁹
        z[4],  # Coefficient concerning x⁹
        z[5],  # Coefficient concerning x⁹
        z[6],  # Coefficient concerning x⁹
        z[7],  # Coefficient concerning x⁹
        z[8],  # Coefficient concerning x⁹
        z[9],  # Coefficient concerning x⁹
        z[10], # Coefficient concerning x⁹
        z[11], # Coefficient concerning x⁹
        z[12], # Coefficient concerning x⁹
        z[13], # Coefficient concerning x⁹
        z[14], # Coefficient concerning x⁹
        z[1],  # Coefficient concerning x⁸
        z[2],  # Coefficient concerning x⁸
        z[3],  # Coefficient concerning x⁸
        z[4],  # Coefficient concerning x⁸
        z[5],  # Coefficient concerning x⁸
        z[6],  # Coefficient concerning x⁸
        z[7],  # Coefficient concerning x⁸
        z[8],  # Coefficient concerning x⁸
        z[9],  # Coefficient concerning x⁸
        z[10], # Coefficient concerning x⁸
        z[11], # Coefficient concerning x⁸
        z[12], # Coefficient concerning x⁸
        z[13], # Coefficient concerning x⁸
        z[14], # Coefficient concerning x⁸
        z[1],  # Coefficient concerning x⁷
        z[2],  # Coefficient concerning x⁷
        z[3],  # Coefficient concerning x⁷
        z[4],  # Coefficient concerning x⁷
        z[5],  # Coefficient concerning x⁷
        z[6],  # Coefficient concerning x⁷
        z[7],  # Coefficient concerning x⁷
        z[8],  # Coefficient concerning x⁷
        z[9],  # Coefficient concerning x⁷
        z[10], # Coefficient concerning x⁷
        z[11], # Coefficient concerning x⁷
        z[12], # Coefficient concerning x⁷
        z[13], # Coefficient concerning x⁷
        z[14], # Coefficient concerning x⁷
        z[1],  # Coefficient concerning x⁶
        z[2],  # Coefficient concerning x⁶
        z[3],  # Coefficient concerning x⁶
        z[4],  # Coefficient concerning x⁶
        z[5],  # Coefficient concerning x⁶
        z[6],  # Coefficient concerning x⁶
        z[7],  # Coefficient concerning x⁶
        z[8],  # Coefficient concerning x⁶
        z[9],  # Coefficient concerning x⁶
        z[10], # Coefficient concerning x⁶
        z[11], # Coefficient concerning x⁶
        z[12], # Coefficient concerning x⁶
        z[13], # Coefficient concerning x⁶
        z[14], # Coefficient concerning x⁶
        z[1],  # Coefficient concerning x⁵
        z[2],  # Coefficient concerning x⁵
        z[3],  # Coefficient concerning x⁵
        z[4],  # Coefficient concerning x⁵
        z[5],  # Coefficient concerning x⁵
        z[6],  # Coefficient concerning x⁵
        z[7],  # Coefficient concerning x⁵
        z[8],  # Coefficient concerning x⁵
        z[9],  # Coefficient concerning x⁵
        z[10], # Coefficient concerning x⁵
        z[11], # Coefficient concerning x⁵
        z[12], # Coefficient concerning x⁵
        z[13], # Coefficient concerning x⁵
        z[14], # Coefficient concerning x⁵
        z[1],  # Coefficient concerning x⁴
        z[2],  # Coefficient concerning x⁴
        z[3],  # Coefficient concerning x⁴
        z[4],  # Coefficient concerning x⁴
        z[5],  # Coefficient concerning x⁴
        z[6],  # Coefficient concerning x⁴
        z[7],  # Coefficient concerning x⁴
        z[8],  # Coefficient concerning x⁴
        z[9],  # Coefficient concerning x⁴
        z[10], # Coefficient concerning x⁴
        z[11], # Coefficient concerning x⁴
        z[12], # Coefficient concerning x⁴
        z[13], # Coefficient concerning x⁴
        z[14], # Coefficient concerning x⁴
        z[1],  # Coefficient concerning x³
        z[2],  # Coefficient concerning x³
        z[3],  # Coefficient concerning x³
        z[4],  # Coefficient concerning x³
        z[5],  # Coefficient concerning x³
        z[6],  # Coefficient concerning x³
        z[7],  # Coefficient concerning x³
        z[8],  # Coefficient concerning x³
        z[9],  # Coefficient concerning x³
        z[10], # Coefficient concerning x³
        z[11], # Coefficient concerning x³
        z[12], # Coefficient concerning x³
        z[13], # Coefficient concerning x³
        z[14], # Coefficient concerning x³
        z[1],  # Coefficient concerning x²
        z[2],  # Coefficient concerning x²
        z[3],  # Coefficient concerning x²
        z[4],  # Coefficient concerning x²
        z[5],  # Coefficient concerning x²
        z[6],  # Coefficient concerning x²
        z[7],  # Coefficient concerning x²
        z[8],  # Coefficient concerning x²
        z[9],  # Coefficient concerning x²
        z[10], # Coefficient concerning x²
        z[11], # Coefficient concerning x²
        z[12], # Coefficient concerning x²
        z[13], # Coefficient concerning x²
        z[14], # Coefficient concerning x²
        z[1],  # Coefficient concerning x
        z[2],  # Coefficient concerning x
        z[3],  # Coefficient concerning x
        z[4],  # Coefficient concerning x
        z[5],  # Coefficient concerning x
        z[6],  # Coefficient concerning x
        z[7],  # Coefficient concerning x
        z[8],  # Coefficient concerning x
        z[9],  # Coefficient concerning x
        z[10], # Coefficient concerning x
        z[11], # Coefficient concerning x
        z[12], # Coefficient concerning x
        z[13], # Coefficient concerning x
        z[0],  # Coefficient concerning 1
        z[1],  # Coefficient concerning 1
        z[2],  # Coefficient concerning 1
        z[3],  # Coefficient concerning 1
        z[4],  # Coefficient concerning 1
        z[5],  # Coefficient concerning 1
        z[6],  # Coefficient concerning 1
        z[7],  # Coefficient concerning 1
        z[8],  # Coefficient concerning 1
        z[9],  # Coefficient concerning 1
        z[10], # Coefficient concerning 1
        z[11], # Coefficient concerning 1
        z[12]  # Coefficient concerning 1
        ]
    
    coefficients_re = vector(Fp, [c[0] for c in coefficients])
    coefficients_im = vector(Fp, [c[1] for c in coefficients])
    assert(not coefficients_im[0])
    
    scaled_modpoly_11 = ScaledModularPolynomial13(Fp, vector)
    g1_star = scaled_modpoly_11.pairwise_product(coefficients_re)
    g2_star = scaled_modpoly_11.pairwise_product(coefficients_im)
    
    def ToPolynomial(c):
        c = Rx([
            sum(c[182:]),
            sum(c[169:182]),
            sum(c[155:169]),
            sum(c[141:155]),
            sum(c[127:141]),
            sum(c[113:127]),
            sum(c[99:113]),
            sum(c[85:99]),
            sum(c[71:85]),
            sum(c[57:71]),
            sum(c[43:57]),
            sum(c[29:43]),
            sum(c[15:29]),
            sum(c[1:15]),
            c[0],
        ])
        return c
    
    g1_star = ToPolynomial(g1_star)
    g2_star = ToPolynomial(g2_star)
    
    
    # vprint('\nEvaluateScaledModularPolynomial(𝓁=7)')
    # vprint(f'g*₁:\t{g1_star}')
    # vprint(f'g*₂:\t{g2_star}\n')
    return g1_star, g2_star
