#!/usr/bin/sage -python
# -*- coding: utf8 -*-

CCYAN = '\033[96m'
CYELLOW = '\33[33m'
CRED = '\033[91m'
CEND = '\033[0m'

import csv
import os
import sys
import argparse

import hashlib
from numpy import quantile, base_repr

# SageMath imports
from sage.all import (
    floor,
    log,
    ZZ,
    GF,
    EllipticCurve,
    PolynomialRing,
)

# Modular polynomials
from miscellaneous.modular_polynomials import ModularPolynomial5

# ----------------------------------------------------
def InverseFreeGCD(g, h):
    R = g.parent()
    x = R.gens()[0]
    
    r = h.leading_coefficient() * R(g)
    s = g.leading_coefficient() * R(h)
    
    deg_r = r.degree()
    deg_s = s.degree()
    while deg_r > 1 and r != s:
        r -= x**(deg_r - deg_s) * s
        t = r.leading_coefficient()
        r *= s.leading_coefficient()
        s *= t
        
        deg_r = r.degree()
        deg_s = s.degree()
        if deg_r <= deg_s:
            (deg_r, deg_s) = (deg_s, deg_r)
            (r, s) = (s, r)
        
    return not ((deg_r == 1) and (r != s))

# ----------------------------------------------------
def GenerateInstance(p: int, seed):
    
    # Prime Field
    Fp = GF(p)
    Rx = PolynomialRing(Fp, name="x")
    x = Rx.gens()[0]

    # Quadratic Field 
    Fp2 = Fp.extension(x**2 + 1, 'i')
    i = Fp2.gen()
    assert(i**2 + 1 == 0)
    Rx = PolynomialRing(Fp2, name="x")
    x = Rx.gens()[0]
    
    # SHAKE_256 algorithm from the hashlib module.
    s = hashlib.shake_256()
    hash_input = hex(seed)[2:].encode()
    s.update(hash_input)
    length = int(floor((p.bit_length() / log(5, 2)) + 0.5))
    digest = s.hexdigest(p.bit_length() // 8)
    path = base_repr(int(digest, 16), base=4)[:length]
    
    # CGL Hash Function using 5-isogenies
    jk_prev = Fp2(287496)                               # This correspond with the j-invariant of E: y² = x³ + 6x² + x
    jk = ModularPolynomial5(x, jk_prev).roots()[3][0]   # We take by default the 6th root as origin
    
    for k in range(0, len(path), 1):
        Dk = Rx(ModularPolynomial5(x, jk) // (x - jk_prev))
        jk_next = Dk.roots()[int(path[k])][0]
        jk_prev = jk
        jk = jk_next
    
    # Next we verify the obtained j-invariant determines a supersingular Montgomery curve
    choices = (jk*(x**2 - 4) - 256*((x**2 - 3)**3)).roots()
    good = choices != []

    for (A, _) in choices:
        E = EllipticCurve(Fp2, [0, A, 0, 1, 0])
        good = good and (E.random_point() * (p + 1) == E(0))
    
    assert(good)
    assert(jk == E.j_invariant())
    
    vprint(f'{CYELLOW}Initial Elliptic Curve{CEND},\tE: y² = x³ + ({A})x² + x with j(E) = {jk}')
    return A

# ----------------------------------------------------
def arguments(args=sys.argv[1:]):
    parser = argparse.ArgumentParser(description="Parses command.")
    parser.add_argument('-a', '--exponent', nargs='?', default=31, type=int, help='Integer a in p = dᵃf - 1 with d=2 or d=12')
    parser.add_argument('-f', '--cofactor', nargs='?', default=1,  type=int, help='Integer f in p = dᵃf - 1 with d=2 or d=12')
    parser.add_argument('-r', '--runs', nargs='?', default=1, type=int, help='Number of experiments (runs) for benchmarking')
    parser.add_argument('-s', '--super', action='store_true', help='Optimized subfield curve detection')
    parser.add_argument('-v', '--verbose', action='store_true', help='Verbose mode')
    parser.add_argument('-e', '--early_stopping', action='store_true', help='For measuring inspected nodes per 10^8 field operations')

    options = parser.parse_args(args)
    return options


# ----------------------------------------------------
def progress_bar(count_value, total, suffix=''):
    bar_length = 100
    filled_up_Length = int(round(bar_length* count_value / float(total)))
    percentage = round(100.0 * count_value/float(total),1)
    bar = '=' * filled_up_Length + '-' * (bar_length - filled_up_Length)
    sys.stdout.write('[%s] %s%s ...%s\r' %(bar, percentage, '%', suffix))
    sys.stdout.flush()
 
# ----------------------------------------------------
def benchmark(d: int, a: int, f: int, runtimes: list, radical=False):
    p = ZZ(d**a * f - 1)
    assert(p.is_prime())
    d = (p + 1).bit_length() // 2
    if radical:
        maximum = log(p * 1.0, 2.0) * 2**d
    else:
        maximum = 2**d
    benchmark = quantile([cost for _, cost in runtimes], [0, 0.25, 0.5, 0.75, 1])
    benchmark = [bench / maximum for bench in benchmark]
    successed = [solved for solved, _ in runtimes]
    
    output = {
        'bits': p.bit_length(),
        '{{a, f}}': [a, f],
        'Min': benchmark[0],
        'Q1': benchmark[1],
        'Median': benchmark[2],
        'Mean': sum([cost for _, cost in runtimes]) / (1.0 * len(runtimes) * maximum),
        'Q3': benchmark[3],
        'Max': benchmark[4],
        'Rate': sum(successed) / (1.0 * len(successed)),
    }
    
    return output
    
# ----------------------------------------------------
def counter(func):
    def wrapper(*args, **kwargs):
        wrapper.count += 1
        # Call the function being decorated and return the result
        return func(*args, **kwargs)
    wrapper.count = 0
    # Return the new decorated function
    return wrapper

# ----------------------------------------------------
def vprint(s):
    if arguments(sys.argv[1:]).verbose:
        print(f'{s}')

# ----------------------------------------------------
def create_csv_file(file_name: str):
    with open(file_name, 'w', newline='') as file:
        writer = csv.writer(file)
        field = ["bits", "[a;f]", "Min", "Q1", "Median", "Mean", "Q3", "Max", "Rate"]
        writer.writerow(field)
        
# ----------------------------------------------------
def append_to_csv_file(file_name: str, data_row: dict):
    with open(file_name, 'a', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(data_row.values())

# ----------------------------------------------------
def add_csv_header(csv_file: str):
    if os.path.isfile(csv_file):
        csv_header = ["bits", "[a;f]", "Min", "Q1", "Median", "Mean", "Q3", "Max", "Rate"]

        with open(csv_file, 'r') as f:
            read_data = f.read()
        if not ",".join(csv_header) in read_data:
            with open(csv_file, 'w') as f:
                f.write(f"{','.join(csv_header)}\n" + read_data)

# ----------------------------------------------------
def process_csv_file(csv_file: str):
    csv_header = ["bits", "[a;f]", "Min", "Q1", "Median", "Mean", "Q3", "Max", "Rate"]
    bits = []
    a_value = []
    f_value = []
    gammas = []
    rates = []
    if os.path.isfile(csv_file):
        with open(csv_file, mode ='r') as f:
            csv_data = csv.reader(f)
            for line in csv_data:
                if line != csv_header:
                    current_bits = f'{line[0]}'
                    
                    af_values = line[1].replace('[', '')
                    af_values = af_values.replace(']', '')
                    current_a, current_f = af_values.split(", ")
                    # current_f = '$\\textsf{' + str(hex(int(current_f, 10)))[2:] + '}$'
                    current_gamma = f'{line[5]}'
                    # current_gamma = str(float(current_gamma) * int(current_bits, 10))
                    current_rate = f'{line[8]}'
                    
                    bits.append(current_bits)
                    a_value.append(current_a)
                    f_value.append(current_f)
                    gammas.append(current_gamma)
                    rates.append(current_rate)
        return bits, a_value, f_value, gammas, rates
    else:
        return None, None, None, None, None

# ----------------------------------------------------
def generate_table(csv_files: list):
    bits = []
    a_value = []
    f_value = []
    gammas = []
    rates = []
    for csv_file in csv_files:
        add_csv_header("../experiments/" + csv_file)
        all_bits, all_a, all_f, all_gammas, all_rates = process_csv_file("../experiments/" + csv_file)
        bits.append(all_bits)
        a_value.append(all_a)
        f_value.append(all_f)
        gammas.append(all_gammas)
        rates.append(all_rates)
    
    
    n = len(bits)
    assert(n == len(bits))
    assert(n == len(a_value))
    assert(n == len(f_value))
    assert(n == len(gammas))
    assert(n == len(rates))
    
    for i in range(0, n, 1):
        m = len(bits[i])
        assert(m == len(bits[i]))
        assert(m == len(a_value[i]))
        assert(m == len(f_value[i]))
        assert(m == len(gammas[i]))
        assert(m == len(rates[i]))
    
    fix_length_output = lambda input: "{:.1f}".format(float(input))
    print(f'\\begin{{tabularx}}{{1.00\\textwidth}}{{L{"R"*(m)}}}')
    print('\\toprule')
    
    algorithms = []
    header = f'\\textbf{{Parameters}} {"& " * m}\\\\'
    print(f'{header}')
    print('$\\log_2{p}$: & ' + ' & '.join(bits[0]) + ' \\\\')
    print('$a$: & ' + ' & '.join(a_value[0]) + ' \\\\')
    print('$f$: & ' + ' & '.join(f_value[0]) + ' \\\\')
    for j in range(0, n, 1):
        print('\\midrule\n%%%%%%%%')
        if '/SEARCHER2.csv' in csv_files[j]:
            naming = '$\\Searcher_2$'
        elif '/SUPERSEARCHER2.csv' in csv_files[j]:
            naming = '$\\SuperSearcher_2$'
        elif '/SEARCHER4.csv' in csv_files[j]:
            naming = '$\\Searcher_4$'
        elif '/SUPERSEARCHER4.csv' in csv_files[j]:
            naming = '$\\SuperSearcher_4$'
        elif '/SEARCHER12.csv' in csv_files[j]:
            naming = '$\\Searcher_{12}$'
        elif '/SUPERSEARCHER12.csv' in csv_files[j]:
            naming = '$\\SuperSearcher_{12}$'
        else:
            print(f'Wrong CSV file name! Try with: SEARCHER2.csv, SEARCHER4.csv, SEARCHER12.csv, SUPERSEARCHER2.csv, SUPERSEARCHER4.csv or SUPERSEARCHER12.csv')
            exit(-1)
        
        algorithms.append(naming)
        header = f'{naming} {"& " * m}\\\\'
        print(f'{header}')
        print('$\\textsf{Avg. }\\gamma$: & ' + ' & '.join([fix_length_output(gammas[j][i]) for i in range(0, m, 1)]) + ' \\\\')
        print('\\textsf{Rate}: & ' + ' & '.join([fix_length_output(rates[j][i]) for i in range(0, m, 1)]) + ' \\\\')
    print('\\bottomrule')
    print('\\end{tabularx}')
    algorithms = ' and '.join(algorithms)
    caption = '\\caption{%\n'
    caption += f'All the numbers correspond with the average of solving 100 random instances by employing {algorithms}.\n'
    caption += 'The rows concerning Avg. $\\gamma$ present the measured average value of $\\gamma$;\n'
    caption += 'that is, the measured average running time of each algorithm is $\\gamma \\cdot 2^n$ where $n = \\frac{1}{2}\\log_2{p}$.\n'
    caption += 'The rates determine the success ratio of all the experiments.\n}'
    print(f'{caption}')

# ----------------------------------------------------
def split_csv_file(csv_file: str):
    csv_header = ["bits", "[a;f]", "Min", "Q1", "Median", "Mean", "Q3", "Max", "Rate"]
    curve_idx = []
    curve_min = []
    curve_1st = []
    curve_med = []
    curve_avg = []
    curve_3rd = []
    curve_max = []
    if os.path.isfile(csv_file):
        with open(csv_file, mode ='r') as f:
            csv_data = csv.reader(f)
            for line in csv_data:
                if line != csv_header:
                    curve_idx.append(line[0])
                    curve_min.append(line[2])
                    curve_1st.append(line[3])
                    curve_med.append(line[4])
                    curve_avg.append(line[5])
                    curve_3rd.append(line[6])
                    curve_max.append(line[7])
        return curve_idx, curve_min, curve_1st, curve_med, curve_avg, curve_3rd, curve_max
    else:
        return None, None, None, None, None, None, None

# ----------------------------------------------------
def generate_plot(csv_files: list):
    curve_idx = []
    curve_min = []
    curve_1st = []
    curve_med = []
    curve_avg = []
    curve_3rd = []
    curve_max = []
    for csv_file in csv_files:
        add_csv_header("../experiments/" + csv_file)
        values_idx, values_1st, values_2nd, values_3rd, values_4th, values_5th, values_6th = split_csv_file("../experiments/" + csv_file)
        curve_idx.append(values_idx)
        curve_min.append(values_1st)
        curve_1st.append(values_2nd)
        curve_med.append(values_3rd)
        curve_avg.append(values_4th)
        curve_3rd.append(values_5th)
        curve_max.append(values_6th)
    
    n = len(curve_min)
    assert(n == len(curve_1st))
    assert(n == len(curve_med))
    assert(n == len(curve_avg))
    assert(n == len(curve_3rd))
    assert(n == len(curve_max))
    
    for i in range(0, n, 1):
        m = len(curve_idx[i])
        assert(m == len(curve_min[i]))
        assert(m == len(curve_1st[i]))
        assert(m == len(curve_med[i]))
        assert(m == len(curve_avg[i]))
        assert(m == len(curve_3rd[i]))
        assert(m == len(curve_max[i]))
    
    for i in range(0, n, 1):
        m = len(curve_idx[i])
        
        print('\\begin{filecontents}{min.dat}')
        for j in range(0, m, 1):
            print(f'{curve_idx[i][j]} {curve_min[i][j]}')
        print('\\end{filecontents}\n')
        
        print('\\begin{filecontents}{qone.dat}')
        for j in range(0, m, 1):
            print(f'{curve_idx[i][j]} {curve_1st[i][j]}')
        print('\\end{filecontents}\n')
        
        print('\\begin{filecontents}{median.dat}')
        for j in range(0, m, 1):
            print(f'{curve_idx[i][j]} {curve_med[i][j]}')
        print('\\end{filecontents}\n')
        
        print('\\begin{filecontents}{qthree.dat}')
        for j in range(0, m, 1):
            print(f'{curve_idx[i][j]} {curve_3rd[i][j]}')
        print('\\end{filecontents}\n')
        
        print('\\begin{filecontents}{max.dat}')
        for j in range(0, m, 1):
            print(f'{curve_idx[i][j]} {curve_max[i][j]}')
        print('\\end{filecontents}\n')

# # ----------------------------------------------------
# def get_combinations(t):
#     L = range(1, t + 1, 1)
#     C = []
#     for k in range(1, t + 1, 1):
#         C += Combinations(L, k).list()

#     print(f'{len(C)}')
#     print(f'{C}')
