(* Verify the focusing integral, constraint propagation, and Legendre entropy primitive. *)
ClearAll[u,k,h,i1,i2,g,v,speed,t,p,lam,a,b,c,B];
(* I1, I2 denote integrals of s h from k to u and (1-s)h from u to 1. *)
inv = (1-u) B - (1-u) i1[u] - u i2[u];
rules = {i1'[u] -> u h[u], i2'[u] -> -(1-u) h[u]};
dinv = Expand[D[inv,u] /. rules];
metricCheck = Simplify[{(D[dinv,u] /. rules) - h[u],
   (inv /. u->1) /. i2[1]->0,
   ((inv-u dinv-B) /. u->k) /. i1[k]->0}];
(* speed denotes the target-metric scalar |phi'|^2. *)
del = u^2-k^2;
constraint = g[u]^2-2u g[u] g'[u]+del*(g'[u]^2+g[u]^2 speed[u])-v[u];
constraintCheck = Together[D[constraint,u] /. {
  g''[u] -> -g[u] speed[u],
  speed'[u] -> (v'[u]/g[u]^2-4u speed[u])/del}];
leg = t*(lam p[t]^2-(t^2-1)*p'[t]^2)-(t^2-1)*p[t]*p'[t];
legCheck = Together[(D[leg,t]-2p'[t]^2) /.
  p''[t]->(lam p[t]-2t p'[t])/(t^2-1)];
(* Constant term from the product of growing and decaying Legendre powers. *)
powerPair = a t^c+b t^(-1-c);
cross = Factor[PowerExpand[Coefficient[Coefficient[
    Expand[leg /. {p[t]->powerPair,p'[t]->D[powerPair,t],lam->c(c+1)}],a],b]]];
crossLimit = Limit[cross,t->Infinity,Assumptions->0<c<1/2];
checks={metricCheck,constraintCheck,legCheck,Factor[crossLimit]};
Print[checks];
checks
