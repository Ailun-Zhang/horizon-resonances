(* Independent spectator Schur-complement check, exact for ell>0 and real e. *)
ClearAll[ell, e1,e2,e3,e4,e5,e6, h, s,l,u,v,b1,b2,m1,m2,t];
yy = {s,l,u,v,b1,b2,m1,m2};
es = {e1,e2,e3,e4,e5,e6};
bs = {b1,b2,m1,m2};
vol = (s(l^2-u^2-v^2)-l(b1^2+6 b2^2+m1^2+2 m2^2)
  +12 u b1 b2+4 u m1 m2
  +b1(e1 m1^2+e2 m1 m2+e3 m2^2)+b2(e4 m1^2+e5 m1 m2+e6 m2^2));
hess = Table[D[vol, yi, yj], {yi,yy},{yj,yy}];
at = Thread[yy -> {1,ell,0,0,0,0,0,0}];
g0 = Simplify[Table[D[-Log[8 vol], yi, yj], {yi,yy},{yj,yy}]/4 /. at,
              Assumptions -> ell > 0];
diag = Diagonal[g0];
factors = FullSimplify[1/Sqrt[diag], Assumptions->ell>0];
h0 = hess /. at;
spec = {5,6,7,8};
spectators = {s->1,l->ell,u->0,v->0};
block = hess[[spec,spec]] /. spectators;
uRow = hess[[3,spec]] /. spectators;
seriesInverse = Inverse[h0[[spec,spec]]];
v3 = Expand[uRow . seriesInverse . (block-h0[[spec,spec]]) .
            seriesInverse . uRow/2];
ass = ell>0 && Element[es,Reals];
gamma = Table[FullSimplify[
   (D[v3, yy[[i]], yy[[j]], yy[[k]]] + 5 D[vol, yy[[i]], yy[[j]], yy[[k]]]/ell^2)
     factors[[i]] factors[[j]] factors[[k]]/40, Assumptions->ass],
   {i,{5,6}},{j,{7,8}},{k,{7,8}}];
(* Independent ordinary quadratic jet of the same fixed-charge expression. *)
dx = Array[xx,8];
dy = Array[zz,8];
y0 = {1,ell,0,0,0,0,0,0};
db = hess /. Thread[yy->dy];
a0 = {0,0,2,0,0,0,0,0};
a1 = {2 dx[[4]],0,0,2 dx[[1]],0,0,0,0};
r0 = LinearSolve[h0,a0];
r1 = LinearSolve[h0,a1-db.r0];
r2 = LinearSolve[h0,-db.r1];
v1 = Expand[dy[[1]]-(a0.r1+a1.r0)/2];
v2 = Expand[-(a0.r2+a1.r1)/2+
   ((2 dx[[3]])^2/2+(a0.dy+a1.y0)^2/4+2 dy[[4]]^2)/ell^2];
real = Join[dx,dy];
normalizedH = FullSimplify[Inverse[DiagonalMatrix[Join[diag,diag]]] .
    Table[D[v2, i,j], {i,real},{j,real}]/4, Assumptions->ass];
detMap = {Det[{{5,1,1},{4,5,2},{24,12,7}}],
          Det[{{7,4,2},{6,5,1},{12,4,5}}]};
<|"V0" -> 1-a0.r0/2, "Linear"->v1,
  "Characteristic"->Factor[CharacteristicPolynomial[normalizedH,h]],
  "GammaMatrices"->gamma,"Benchmark"->FullSimplify[
     {gamma[[1,1,1]],gamma[[1,2,2]],gamma[[2,1,2]]} /.
     Thread[es->{1,0,0,0,0,0}], Assumptions->ell>0],
  "CouplingMapBlockDeterminants"->detMap|>
