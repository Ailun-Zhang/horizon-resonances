(* Independent exact coordinate calculation of the heavy-mode quartic of App. D.6.
   Run with wolframscript -file check_quartic.wl in this folder. *)
ClearAll[u,v,a,b,q];
vars = {u,v};
vol = 3 u v (u+v)/2;
dd = Table[D[vol,i,j],{i,vars},{j,vars}];
mass = dd /. {u->1,v->-1};
metric = Table[D[-Log[vol],i,j],{i,vars},{j,vars}]/4;
inverse = Simplify[Inverse[metric]];
p = {1,-1};
moment = p.Grad[vol,vars];
vaxis = (q^2+moment^2-vol p.dd.p)/(2 vol);
axialH = (q mass+mass.inverse.mass/4)/vol;
critical = {u->1,v->1,q->Sqrt[6]};
unit = {-1-Sqrt[6]/3,1-Sqrt[6]/3};
hy = Simplify[Table[D[vaxis,i,j],{i,vars},{j,vars}]/.critical];
force = Simplify[Grad[unit.axialH.unit/2,vars]/.critical];
bare = Simplify[((unit.mass.unit)^2/(8 vol))/.critical];
Print[{Simplify[unit.metric.unit/.critical],Simplify[axialH.unit/.critical],
       hy, force, Simplify[-LinearSolve[hy,force]], bare,
       Simplify[(bare-force.LinearSolve[hy,force]/2)/(vaxis/.critical)]}];
