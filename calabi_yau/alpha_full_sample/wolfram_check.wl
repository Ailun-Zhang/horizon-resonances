(* Independent K,W construction; no import or translation of cy_core's V. *)
ClearAll[parse, makeModel, checkPoint, x1, x2, y1, y2, ep, tt1, tt2];
parse[s_String] := Module[{parts, mantissa, exponent, dot, decimals},
  parts = StringSplit[s, "e"]; mantissa = First[parts];
  exponent = If[Length[parts] == 2, ToExpression[Last[parts]], 0];
  dot = StringPosition[mantissa, "."];
  decimals = If[dot == {}, 0, StringLength[mantissa] - dot[[1,1]]];
  ToExpression[StringDelete[mantissa, "."]] 10^(exponent-decimals)
];
parse[n_Integer] := n;
root = DirectoryName[$InputFileName];
coords = {x1, x2, y1, y2};
assumptions = Element[{x1, x2, y1, y2, ep}, Reals] && y1 > 0 && y2 > 0;
makeModel[name_, charge_] := Module[{cubic, vol, kk, gg, ww, cov, potential, grad, hess},
  cubic = If[name == "bicubic", (3 tt1^2 tt2 + 3 tt1 tt2^2)/2,
    (9 tt1^3 + 9 tt1^2 tt2 + 3 tt1 tt2^2)/6];
  vol = cubic /. {tt1 -> y1, tt2 -> y2};
  kk = -Log[8 vol - 4 ep];
  gg = Table[D[kk, coords[[i+2]], coords[[j+2]]]/4, {i, 2}, {j, 2}];
  ww = charge[[1]] + charge[[2]] tt1 + charge[[3]] tt2
    + charge[[5]] D[cubic, tt1] + charge[[6]] D[cubic, tt2]
    - charge[[4]] (cubic + 2 I ep);
  ww = Expand[ww /. {tt1 -> x1 + I y1, tt2 -> x2 + I y2}];
  cov = Table[D[ww, coords[[i]]] - I D[kk, coords[[i+2]]] ww/2, {i, 2}];
  potential = Together[ComplexExpand[Re[ww]^2 + Im[ww]^2 +
      Re[cov].Inverse[gg].Re[cov] + Im[cov].Inverse[gg].Im[cov]]/(8 vol-4 ep)];
  grad = D[potential, {coords}];
  hess = D[potential, {coords, 2}];
  <|"V" -> potential, "grad" -> grad, "H" -> hess, "g" -> gg, "D" -> vol|>
];
checkPoint[name_, charges_, point_, epsilon_, reference_] := Module[
  {m, rules, vv, dd, hh, gg, bigG, spectrum, cc, residual},
  m = makeModel[name, charges];
  rules = Join[Thread[coords -> N[point, 80]], {ep -> N[epsilon, 80]}];
  {vv, dd, hh, gg} = N[Lookup[m, {"V", "grad", "H", "g"}] /. rules, 70];
  bigG = ArrayFlatten[{{gg, ConstantArray[0, {2,2}]}, {ConstantArray[0, {2,2}], gg}}];
  spectrum = Sort[Eigenvalues[{hh/(2 vv), bigG}]];
  cc = (Sqrt[1+4 spectrum]-1)/2;
  residual = Sqrt[Abs[dd.Inverse[bigG].dd]]/vv;
  <|"model" -> name, "gradient_residual" -> ToString[residual, InputForm],
    "max_h_error" -> ToString[Max[Abs[spectrum - (parse /@ reference["h"])]], InputForm],
    "max_c_error" -> ToString[Max[Abs[cc - (parse /@ reference["c"])]], InputForm],
    "relative_V_error" -> ToString[Abs[vv/parse[reference["V"]]-1], InputForm],
    "c" -> (ToString[#, InputForm]& /@ cc),
    "h" -> (ToString[#, InputForm]& /@ spectrum)|>
];
benchmark = Import[FileNameJoin[{root,"benchmark.json"}], "RawJSON"];
res = checkPoint["bicubic", parse /@ benchmark["charges"], parse /@ benchmark["corrected"]["point"],
  -162 Zeta[3]/(16 Pi^3), benchmark["corrected"]];
Export[FileNameJoin[{root,"wolfram_benchmark.json"}], res, "RawJSON"];
KeyTake[res, {"model", "gradient_residual", "max_h_error", "max_c_error", "relative_V_error"}]
