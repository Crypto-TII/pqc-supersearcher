from sage.all import (
    factor,
    floor,
    log,
    ZZ,
)
exponents = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹']

# +++++++++++++++++++++++
def xgcd(a: int, b: int):
    prev_x, x = 1, 0
    prev_y, y = 0, 1
    while b:
        q, r = divmod(a, b)
        x, prev_x = prev_x - q * x, x
        y, prev_y = prev_y - q * y, y
        a, b = b, r
    return a, prev_x, prev_y


def get_prime(a: int, s: int, b: int, t: int):
    a_times_s = abs(a * s)
    b_times_t = abs(b * t)
    diff = a_times_s - b_times_t
    assert (diff == 1 or diff == -1)
    if diff == 1:
        return ZZ(2 * b_times_t + 1)
    else:
        return ZZ(2 * a_times_s + 1)


def get_key(my_dict: dict, val: int):
    for key, value in my_dict.items():
        if val == value:
            return key
    return None


def check(f: int, bits: int, smooth: int):
    factors = {}
    factors.update(factorint(f))
    factors_bit = {l: l.bit_length() for l in factors.keys()}
    check = False
    smoothness = max(factors_bit.values())
    cofactor = 1
    if smoothness <= bits:
        check = True
        while smoothness > smooth and bool(factors_bit):
            ell = get_key(factors_bit, smoothness)
            cofactor *= ell
            factors_bit.pop(ell)
            if bool(factors_bit):
                smoothness = max(factors_bit.values())
            else:
                check = False
                smoothness = smoothness

    return factors, factors_bit, smoothness, check, cofactor


def search(a: int, b: int, w: int, twist=False):
    limit = floor(2**w / (a * b))
    d, s, t = xgcd(a, b)
    assert(d == 1)
    primes = []
    for k in range(-limit, limit, 1):
        sk = s + k * b
        tk = t - k * a
        p = get_prime(a, sk, b , tk)
        bits = p.bit_length()
        if p.is_prime() and bits == w and (p % 4 == 3):
            pp1 = factor(p + 1)
            pm1 = factor(p - 1)
            if (not twist) and (pp1[0][1] >= ((bits + 1) // 2)):
                print(f'[bits: {bits}] p + 1: {pp1}')
                primes.append(p)
                break
            if twist and (pm1[0][1] >= ((bits + 1) // 2)):
                print(f'[bits: {bits}] p - 1: {pm1}')
                primes.append(p)
                break
    
    return primes

if __name__ == '__main__':
    
    primes = []
    print("\n// 1st set of tentative primes [Super]Searcher2")
    for w in range(31, 51, 1):
        c = w // 2 - 1
        a = 2**c
        d = floor(c / log(3, 2)) - 1
        b = 3**d
        primes += search(a, b, w)
    
    print('')
    arguments = ''
    for p in primes:
        fcts = factor(p + 1)
        a = fcts[0][1]
        c = 2**a
        assert(not (p + 1) % c)
        f = (p + 1) // 2**a
        # print(f'sage -python main.py -a {a} -f {f} -r $n')
        # print(f'sage -python main.py -a {a} -f {f} -r $n -s')
        arguments += f'\"{a} {f}\" '
    
    print(f'declare -a ARGUMENTS_1ST=({arguments})')
    
    # Below primes do not satisfies p = 3 mod 4
    # print("\n// Fourth set of tentative primes")
    # for w in range(31, 64, 1):
    #     c = w // 2 - 1
    #     a = 2**c
    #     d = floor(c / log(3, 2)) - 1
    #     b = 3**d
    #     primes = search(a, b, w, twist=True)