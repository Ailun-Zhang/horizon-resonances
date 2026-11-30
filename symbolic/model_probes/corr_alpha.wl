(* Exact i epsilon corrected special-geometry checks. Run with the official
   WolframLanguageEvaluator: Get[absolute path to corr_alpha.wl].
   Or: wolfram.exe -script corr_alpha.wl. All output stays beside this file. *)
ClearAll["Global`*"];
root = DirectoryName[$InputFileName];
reals[expr_] := Factor[ComplexExpand[expr]];
ser[expr_] := FullSimplify[Normal[Series[expr, {eps, 0, 1}]]];
potential[ww_, kk_, gg_, xx_, yy_] := Module[{dd},
  dd = Table[D[ww, xx[[a]]] - I D[kk, yy[[a]]] ww/2, {a, Length[xx]}];
  reals[(ww Conjugate[ww] + dd.Inverse[gg].Conjugate[dd]) Exp[kk]]
];
data[pot_, gg_, xx_, yy_, yy0_, qval_] := Module[
  {nn, zz, shifts, sub, sol, gm, hs, val},
  nn = Length[xx]; zz = Join[xx, yy];
  shifts = Array[aa, nn];
  sub = Join[Thread[xx -> ConstantArray[0, nn]],
    Thread[yy -> yy0 (1 + eps shifts)], {q -> qval}];
  sol = First[Solve[Thread[
      Coefficient[ser[Table[D[pot, yy[[a]]], {a, nn}] /. sub], eps, 1]
        == ConstantArray[0, nn]], shifts]];
  gm = ArrayFlatten[{{gg, 0 gg}, {0 gg, gg}}];
  hs = ser[(Inverse[gm].Table[D[pot, zz[[a]], zz[[b]]],
        {a, 2 nn}, {b, 2 nn}]/(2 pot)) /. sub /. sol];
  val = ser[pot /. sub /. sol];
  <|"relative_y_shift" -> (shifts /. sol), "Q2" -> val,
    "H" -> hs, "h_axion" -> ser[Eigenvalues[hs[[1 ;; nn, 1 ;; nn]]]],
    "h_dilaton" -> ser[Eigenvalues[hs[[nn + 1 ;; 2 nn, nn + 1 ;; 2 nn]]]]|>
];

xx3 = {x}; yy3 = {y};
kk3 = -Log[8 y^3 - 4 eps]; gg3 = {{D[kk3, {y, 2}]/4}};
vv3 = potential[q + 3 (x + I y)^2, kk3, gg3, xx3, yy3];
t3bps = data[vv3, gg3, xx3, yy3, {1}, -1];
t3nb = data[vv3, gg3, xx3, yy3, {1}, 1];

xx2 = {x1, x2}; yy2 = {y1, y2}; tt2 = xx2 + I yy2;
dd2 = y1 y2^2/2; kk2 = -Log[8 dd2 - 4 eps];
gg2 = Table[D[kk2, yy2[[a]], yy2[[b]]]/4, {a, 2}, {b, 2}];
vv2 = potential[q + tt2[[2]]^2 + tt2[[1]] tt2[[2]], kk2, gg2, xx2, yy2];
st2bps = data[vv2, gg2, xx2, yy2, {2, 1}, -1];
st2nb = data[vv2, gg2, xx2, yy2, {2, 1}, 1];
vv2z = potential[1 - tt2[[2]]^2 + tt2[[1]] tt2[[2]], kk2, gg2, xx2, yy2];
st2z = data[vv2z, gg2, xx2, yy2, {2, 1}, 1];

(* Nontrivial connection cancellation for D0-D6. *)
zz = {x, y}; gm3 = gg3[[1, 1]] IdentityMatrix[2]; gi3 = Inverse[gm3];
vv06 = potential[1 - (x + I y)^3 - 2 I eps, kk3, gg3, xx3, yy3];
hh06 = Table[D[vv06, zz[[a]], zz[[b]]], {a, 2}, {b, 2}];
conn = Table[FullSimplify[Sum[gi3[[l, m]]
    (D[gm3[[m, j]], zz[[i]]] + D[gm3[[m, i]], zz[[j]]]
      - D[gm3[[i, j]], zz[[m]]])/2, {m, 2}]], {l, 2}, {i, 2}, {j, 2}];
ord06 = Table[D[vv06, zz[[i]], zz[[j]], zz[[j2]]], {i, 2}, {j, 2}, {j2, 2}];
cov06 = Table[ord06[[i, j, j2]] - Sum[
    conn[[l, j, j2]] hh06[[i, l]] + conn[[l, i, j]] hh06[[l, j2]]
      + conn[[l, i, j2]] hh06[[j, l]], {l, 2}], {i, 2}, {j, 2}, {j2, 2}];
rp06 = {x -> a eps, y -> 1 + b eps};
sh06 = First[Solve[Thread[Coefficient[
    ser[Table[D[vv06, zz[[j]]], {j, 2}] /. rp06], eps, 1] == {0, 0}], {a, b}]];
hb06 = ser[(hh06/(2 gg3[[1, 1]] vv06)) /. rp06 /. sh06];
us = {1, 15 eps/8}; wf = {-15 eps/8, 1};
contraction[t_] := ser[(Sum[t[[i, j, j2]] wf[[i]] us[[j]] us[[j2]],
      {i, 2}, {j, 2}, {j2, 2}]/(20 vv06 gg3[[1, 1]]^(3/2))) /. rp06 /. sh06];
t3d06 = <|"point_shift" -> ({a, b} /. sh06), "H" -> hb06,
  "Q2" -> ser[vv06 /. rp06 /. sh06],
  "continued_cov_signed" -> contraction[cov06],
  "continued_ord_signed" -> contraction[ord06]|>;

(* Reflection protection: an odd number of axions gives zero at x=0.
   Because G is block diagonal, independent of x, the same parity holds
   for the covariant tensor. These checks are exact for all epsilon. *)
checks = <|
  "t3_reflection" -> (Factor[(vv3 /. x -> -x) - vv3] === 0),
  "st2_reflection" -> (Factor[(vv2 /. {x1 -> -x1, x2 -> -x2}) - vv2] === 0),
  "t3_xyy" -> (Factor[D[vv3, x, y, y] /. x -> 0] === 0),
  "st2_xyy" -> (FullSimplify[Table[D[vv2, xx2[[a]], yy2[[b]], yy2[[c]]] /.
      Thread[xx2 -> {0, 0}], {a, 2}, {b, 2}, {c, 2}]] === ConstantArray[0, {2, 2, 2}]),
  "t3_BPS_H" -> (t3bps["H"] === 2 IdentityMatrix[2]),
  "st2_BPS_H" -> (st2bps["H"] === 2 IdentityMatrix[4]),
  "D0D6_cov_to_first_order" -> (t3d06["continued_cov_signed"] === 0)
|>;
output = <|"convention" -> "F=-D+i eps(X0)^2; K=-log(8D-4eps); G=g plus g",
  "t3_BPS_D0D4" -> t3bps, "t3_nonBPS_D0D4" -> t3nb,
  "st2_BPS_D0D4" -> st2bps, "st2_nonBPS_Zneq0_D0D4" -> st2nb,
  "st2_nonBPS_Z0_D0D4" -> st2z, "t3_nonBPS_D0D6" -> t3d06,
  "exact_checks" -> checks|>;
Export[FileNameJoin[{root, "corr_wolfram.log"}], ToString[output, InputForm], "Text"];
output
