#!/usr/bin/sage -python
# -*- coding: utf8 -*-

# Some examples

import sys
from timeit import timeit
import multiprocessing as mp
from numpy import random, base_repr

sys.path.append('..')

from miscellaneous.utils import (
    GenerateInstance,
    vprint,
    arguments,
    benchmark,
    counter,
    progress_bar,
    append_to_csv_file,
)
    
from lib import (
    GetTorsionBasis,
    Searcher,
    TestPath,
    inspected,
)

# SageMath imports
from sage.all import (
    GF,
    ZZ,
)
    
# Decorate main() with the counter() decorator
@counter
def main(a: int, f: int, seed, supersearcher=False, early_stopping=False):        
    
    p = ZZ(12**a * f - 1)
    assert(p.is_prime())
    h = len(base_repr(p + 1, base=12)) // 2
    assert(a >= h)
    
    vprint(f'\nField characteristic,\tp: 12^{a} × {f} - 1')
    A = GenerateInstance(p, seed=seed)
    xP, xQ, xR = GetTorsionBasis(A, a, f)
    path, runtime, cost = Searcher([A + 2, A - 2], xP, xQ, xR, h, supersearcher=supersearcher, early_stopping=early_stopping)
    
    star  = {True: 1, False: 0}[supersearcher]

    vprint(f'Path,   b:\t{path}')
    vprint(f'Running time:')
    vprint(f'\t#(Point doublings):\t{runtime[0]}')
    vprint(f'\t#(Point additions):\t{runtime[1]}')
    vprint(f'\t#(12-Isogeny eval.):\t{runtime[2]}')
    vprint(f'\t#(12-isogeny curve):\t{runtime[3]}')
    vprint(f'\t#(Subfield checks):\t{runtime[4]}')
    vprint(f'\t#(Inspected nodes):\t{(1 + star*inspected) * runtime[4]}')
    vprint(f'\t#(Basefield muls.):\t{int(cost)}')
    vprint(f'\t#(Basefield muls.)/12ʰ:\t{cost / 12**h}')
    
    if not path is None:
        jF = TestPath(A, xP, xQ, xR, path, h)
        assert(jF in GF(p))
        return 1, cost
    
    return 0, cost

def task(a: int, f: int, supersearcher: bool, seed:int):
    return main(a, f, seed, supersearcher=supersearcher)

if __name__ == '__main__':
    # ---------------------------------------------------- Setup
    a = arguments(sys.argv[1:]).exponent
    f = arguments(sys.argv[1:]).cofactor
    r = arguments(sys.argv[1:]).runs
    s = arguments(sys.argv[1:]).super
    v = arguments(sys.argv[1:]).verbose
    
    runtimes = []
    if v:
        e = arguments(sys.argv[1:]).early_stopping
        p = ZZ(12**a * f - 1)
        seed = random.randint(0, 2**63 - 1)
        print(f'\nAll experiments took {timeit(lambda: runtimes.append(main(a, f, seed, supersearcher=s, early_stopping=e)), number=1)} seconds\n')
    else:
        # We do the benchmark in parallel
        cores = 10
        p = ZZ(12**a * f - 1)
        seeds = [random.randint(0, 2**63 - 1) for _ in range(0, cores, 1)]
        assert(len(set(seeds)) == cores)
        
        with mp.Pool(cores) as pool:
            assert(pool._processes == cores)
            for number in range(0, r, cores):
                progress_bar(number, r, suffix=' Experiments')
                # prepare arguments for reach call to target function
                inputs = [(a, f, s, seeds[k]) for k in range(0, cores, 1)]
                # call the function for each item in parallel with multiple arguments
                runtimes += list(pool.starmap(task, inputs))
            progress_bar(r, r, suffix=' Experiments\n')
    
    OPT = {True:'SUPER', False:''}[s]
    if not v:
        d = 12
        append_to_csv_file(f'../experiments/{OPT}SEARCHER12.csv', benchmark(d, a, f, runtimes))
