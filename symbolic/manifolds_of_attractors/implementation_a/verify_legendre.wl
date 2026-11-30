(* Independent kernel check. Get this file in Wolfram Language. The radial
   interval is 0 < k < 1, k <= u <= 1 and t=u/k >= 1. No file is written. *)
Module[{u, k, t, h, op, fields, flat, mixed, fast, moment, residue,
        checks, residues, slopes, c, vertex, b},
  h = {1, t, t^2 - 1/3};
  op[n_, f_, v_, cap_] := D[(v^2 - cap^2) D[f, v], v] - n (n + 1) f;
  flat = (u^2 - 1)/6 + k^2 Log[(u + k)/(1 + k)]/3;
  mixed = (u^3 + k^2 u - 1 - k^2)/(4 (3 - k^2));
  fast = h[[3]] Log[1 + t] + 7 t^2/6 - t - 4/9;
  fields = {op[0, flat, u, k] - u^2,
            op[0, mixed, u, k] - u (3 u^2 - k^2)/(3 - k^2),
            op[2, fast, t, 1] - 5 t^2};
  moment[f_] := With[{a = Integrate[f, t]}, Factor[a - (a /. t -> 1)]];
  residue[n_, f_] := SeriesCoefficient[
      Cancel[moment[h[[n + 1]] f]^2/((t^2 - 1) h[[n + 1]]^2)], {t, Infinity, 1}];
  residues = {residue[2, t^2], residue[0, t h[[3]]],
              residue[1, t h[[3]]], residue[0, t^2], residue[1, t]};
  slopes = Table[FullSimplify[Pi Gamma[c + 1]^2/
          (2^(2 c + 1) Gamma[c + 1/2] Gamma[c + 3/2])], {c, 0, 2}];
  vertex = Integrate[5 u^2 (3 u^2 - k^2)/(3-k^2), {u, k, 1},
                      Assumptions -> 0 < k < 1];
  checks = {Simplify[fields, 0 < k < 1 && k <= u <= 1 && t >= 1] === {0,0,0},
            residues === {-8/225,0,-32/2025,-2/9,-2/9},
            slopes === {1,1/3,4/45},
            Together[moment[t h[[3]]]/(t^2 - 1) - (3 t^2 + 1)/12] === 0,
            SeriesCoefficient[Sqrt[1 + b^2] (vertex /. k -> b/Sqrt[1+b^2]),
                              {b, 0, 5}] === -4/9};
  <|"Verified" -> And @@ checks, "Checks" -> checks,
    "ExchangeResidues" -> residues, "ResponseSlopes" -> slopes|>
]
