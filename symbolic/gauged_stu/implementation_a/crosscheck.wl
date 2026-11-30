(* Independent Wolfram Language checks, with h = 4 G and R_h = 1. *)
Module[{a, t, d, mphi, ax, x, y, v, w, mat, metric, tr, hess, tests},
  a = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  t = 1/16;
  d = 1 + 6 t;
  mphi = 2 (1 + 2 t)/d;
  ax = (2 (1 + 3 t) ConstantArray[1, {3, 3}] - 2 t IdentityMatrix[3])/d;
  mat = {{Exp[x], Exp[x] y}, {Exp[x] y, Exp[-x] + Exp[x] y^2}};
  metric = DiagonalMatrix[{1, Exp[2 x]}];
  tr = Tr[mat];
  hess = {{D[tr, {x, 2}], D[tr, x, y] - D[tr, y]},
          {D[tr, x, y] - D[tr, y], D[tr, {y, 2}] + Exp[2 x] D[tr, x]}};
  tests = <|
    "dilaton weights" -> (Transpose[a].a == 4 IdentityMatrix[3]),
    "hyperbolic Hessian" -> FullSimplify[hess == tr metric],
    "coset determinant" -> (Expand[Det[mat]] == 1),
    "electric dilaton mass" -> (mphi == 18/11),
    "sign-flipped axion masses" -> (Sort[Eigenvalues[ax]] == {-1/11, -1/11, 56/11}),
    "strict dyonic bound" -> FullSimplify[6 (1 + v)/(1 + 2 v) < 6, v > 0],
    "quadratic log divisor" -> FullSimplify[
      D[w^2 D[w^2 Log[w], w], w] - 6 w^2 Log[w] == 5 w^2, w > 0]
  |>;
  If[AllTrue[Values[tests], TrueQ], tests, Failure["STU check", tests]]
]
