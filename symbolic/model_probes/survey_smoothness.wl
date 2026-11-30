(* A regular nonBPS Z=0 point requires a nonzero complex v with d_abc v^b v^c=0.
   These projective charts exclude such a vector for the smooth tested cubics. *)
Clear[u,v,w];
ds={u^3/6+u^2v+3u v^2/2+v^3/6,-u^3/20+u v^2/2,u v w-u^3/20-v^3/50-3w^3/100,u v w-u^3/10-v^3/20-w^3/50+u^2v/50};
domains={{u,v},{u,v},{u,v,w},{u,v,w}};
checks=Table[Table[GroebnerBasis[Join[D[ds[[j]],{domains[[j]]}],{chart-1}],domains[[j]]],{chart,domains[[j]]}],{j,4}];
Print[InputForm[checks]]; checks
