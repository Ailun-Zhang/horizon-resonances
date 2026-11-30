(* Exact check from the special-Kähler superpotential, using real x,y and y1,y2>0. *)
Module[{ys = {y1, y2}, xs = {x1, x2}, p = {1, -1}, volume, g, inv, m, z,
  w, dw, full, along, unit, origin, v0, saxionHessian, coupling, frozen},
 volume = 3 y1 y2 (y1 + y2)/2;
 g = -Table[D[Log[volume], i, j], {i, ys}, {j, ys}]/4;
 inv = Simplify[Inverse[g]];
 m = Table[Sum[p[[k]] D[volume, i, j, ys[[k]]], {k, 2}], {i, ys}, {j, ys}];
 z = xs + I ys;
 w = Sqrt[6] + z.m.z/2;
 dw = m.z + I w Table[D[volume, i], {i, ys}]/(2 volume);
 full = Together[ComplexExpand[w Conjugate[w] + dw.inv.Conjugate[dw]]/(8 volume)];
 unit = {-1-Sqrt[6]/3, 1-Sqrt[6]/3};
 along = full /. Thread[xs -> f unit];
 origin = {y1 -> 1, y2 -> 1, f -> 0};
 v0 = Simplify[along /. origin];
 saxionHessian = Simplify[Table[D[along, i, j], {i, ys}, {j, ys}] /. origin];
 coupling = Simplify[Table[D[along, {f, 2}, i]/2, {i, ys}] /. origin];
 frozen = Simplify[D[along, {f, 4}]/24 /. origin];
 Print[<|"Vstar" -> v0, "norm2" -> Simplify[unit.(g/.origin).unit],
   "Hyy" -> saxionHessian, "b" -> coupling, "frozen quartic" -> frozen,
   "relaxed normalized quartic" ->
     Simplify[(frozen - coupling.LinearSolve[saxionHessian, coupling]/2)/v0]|>];
]
