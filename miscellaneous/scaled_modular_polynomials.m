clear;
R<x, u,v> := PolynomialRing(Rationals(), 3);

L := [2, 3, 5, 7, 11, 13];
for ell in L do
    d_ell := ell + 1;  mod_poly := (R! (v^d_ell * Evaluate(ClassicalModularPolynomial(ell), [x, u/v])));
    printf "\n//   ell: \t%o", ell;
    printf "\n// d_ell:\t%o", d_ell;

    printf "\nscaled_modpoly_%o = vector(GF(p), %o)\n", ell, Coefficients(mod_poly);
    printf "\nscaled_modpoly_%o = vector(GF(p), %o)\n", ell, Monomials(mod_poly);
end for;

exit;