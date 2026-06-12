clear;
R<x, j> := PolynomialRing(Rationals(), 2);

L := [2, 3, 5, 7, 11, 13];
for ell in L do
    d_ell := ell + 1;  mod_poly := (R! Evaluate(ClassicalModularPolynomial(ell), [x, j]));
    printf "\n//   ell: \t%o", ell;
    printf "\n// d_ell:\t%o", d_ell;

    printf "\nmodpoly_%o = %o\n", ell, mod_poly;
end for;

exit;