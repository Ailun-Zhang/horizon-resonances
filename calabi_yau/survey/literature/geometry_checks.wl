(* Exact classical geometry and perturbative normalization checks. *)
(* u,v are real; log D is taken only where D>0; metric formulas continued algebraically outside. *)
(* Check 1 *)
Clear[u,v,U,V,dd,met]; dd={3 u v(u+v)/2,u(3u^2+3u v+v^2)/2,4u^3/3+2u^2 v,2u^3/3+u^2 v}; met=Table[-D[Log[dd[[k]]],{{u,v},2}]/4,{k,4}]; {Factor /@ (Det /@ met), Factor[dd[[2]] /. v -> (Sqrt[3] V - 3u)/2], Simplify[{Zeta[3] (-162)/(16Pi^3), Zeta[3] (-540)/(16Pi^3)}] // N[#,50]&, FullSimplify[met[[1]],Assumptions->u>0&&v>0]}

(* Check 2 *)
Clear[u,v,s,t,a,b,c,d,del,mt]; del[a_,b_,c_,d_]:=b^2 c^2-4a c^3-4b^3 d-27a^2 d^2+18a b c d; mt[dd_]:=Simplify[-D[Log[dd],{{u,v},2}]/4]; {del[0,3/2,3/2,0],del[3/2,3/2,1/2,0],Factor[Det[mt[u(u^2+v^2)]]], FullSimplify[mt[u(u^2+v^2)][[2,2]]], Expand[(4u^3/3+2u^2 v)/. {u->t,v->s-2t/3}],Expand[(2u^3/3+u^2 v)/. {u->t,v->s-2t/3}], Reduce[u>0&&Det[mt[u(u^2+v^2)]]>0&&mt[u(u^2+v^2)][[2,2]]>0,{u,v},Reals]}

(* Check 3 *)
Clear[X0,X1,X2,x1,x2,y1,y2,eps,ff,xx,pvec]; xx={X0,X1,X2};ff=-(3/2)X1 X2(X1+X2)/X0+I eps X0^2;pvec=D[ff,#]&/@xx;FullSimplify[I(Conjugate[xx].pvec-xx.Conjugate[pvec])/.{X0->1,X1->x1+I y1,X2->x2+I y2},Assumptions->Element[{x1,x2,y1,y2,eps},Reals]&&y1>0&&y2>0]

