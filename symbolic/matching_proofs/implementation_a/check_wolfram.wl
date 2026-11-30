(* Run Get["absolute/path/to/check_wolfram.wl"] in a local Wolfram kernel. *)
Module[{t, z, ell, lt, ulog, n, d, a, s, op, h, core, b, quotient, rem,
    antiderivative, numerator, weight, logs, coefficient, results, wronskian,
    wronskians, report},
  op[n_, y_] := D[(t^2 - 1) D[y, t], t] - n (n + 1) y;
  h = t^2 - 1/3;
  core = h (ell + Log[1 + t]) - t - 1/18;
  b = t^5/5 - t^3/9;
  {quotient, rem} = PolynomialQuotientRemainder[b, t + 1, t];
  antiderivative = b (ell + Log[1+t]) - Integrate[quotient, t] -
    rem Log[t+1] - t^4/4 - t^3/54;
  numerator = 10 (antiderivative - (antiderivative /. t -> 1));
  weight = numerator/((t^2-1) t^2);
  coefficient[e_, power_] := Expand[SeriesCoefficient[
    (e /. Log[1+t] -> lt + Log[1+z]) /. t -> 1/z, {z, 0, power}]];
  logs[e_] := Expand[e - (e /. {ell -> 0, lt -> 0})];
  results = {
    "fast equation residual" -> FullSimplify[op[2,core]-5 t^2, t>1],
    "fast decaying coefficient" -> SeriesCoefficient[core,{t,Infinity,3}],
    "primitive at one and division remainder" -> {b /. t->1, rem},
    "J derivative residual" -> FullSimplify[D[numerator,t]-10 t^2 core,t>1],
    "J constant-power logarithms" -> logs[coefficient[numerator,0]],
    "t^-4 integrand logarithms" -> logs[coefficient[weight,4]],
    "restored u^-2 coefficient of log k" ->
      Coefficient[Expand[-logs[coefficient[weight,4]]/3 /. lt->ulog-ell],ell],
    "dilogarithm operator residual" ->
      FullSimplify[op[1,t PolyLog[2,(1-t)/2]]+(3t+2)Log[(t+1)/2]+t,t>1],
    "horizon recursion residual" ->
      FullSimplify[op[d,(t-1)^n]-
        (n (n+1)-d(d+1))(t-1)^n-2n^2(t-1)^(n-1),t>1],
    "infinity recursion residual" ->
      FullSimplify[op[d,t^a]-(a-d)(a+d+1)t^a+a(a-1)t^(a-2),t>1],
    "half-degree obstruction" ->
      ((s+2)(s+1)/(2s+1) /. s->-3/2)
  };
  If[!TrueQ[FullSimplify[(Last /@ results) ==
      {0,4/45,{4/45,-4/45},0,8(lt-ell)/9,8(lt-ell)/9,16/27,0,0,0,1/8}]],
    Print["FAIL ",results]; Return[$Failed]];
  wronskian[degree_, point_] := Module[{p,q},
    p=LegendreP[degree,0,3,t]; q=LegendreQ[degree,0,3,t];
    1+N[((t^2-1)(p D[q,t]-D[p,t] q) /. t->point),75]];
  wronskians = Flatten[Table[wronskian[degree,point],
    {degree,{1/3,1/2,3/4,2,5/2}}, {point,{5/4,7/2}}]];
  If[!TrueQ[Max[Abs[wronskians]]<10^-65],
    Print["FAIL Wronskian ",wronskians]; Return[$Failed]];
  (* Use plain stable names instead of Module-local symbol suffixes in the log. *)
  report = StringRiffle[Join[
    {"Wolfram Language " <> $Version, "Real t>1, k>0; ell=log(k), lt=log(t)."},
    (("PASS " <> First[#] <> " = " <>
      ToString[Last[#] /. {ell->Symbol["ell"],lt->Symbol["lt"]},InputForm])& /@ results),
    {"PASS type-3 Legendre P,Q Wronskians at ten points, 75 digits, tolerance 10^-65."}
  ],"\n"];
  report
]
