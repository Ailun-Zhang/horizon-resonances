ClearAll[x1,x2,y1,y2,a,b1,b2];
vars={x1,x2,y1,y2}; ys={y1,y2}; xs={x1,x2};
check[Dpoly_]:=Module[{p={1,1},dp,da,A,g,q0,qx,qx0,pD,V,V0,g0,u0,norm,u,h0,tt,b,eff,gradser},
dp=Dpoly/.Thread[ys->p]; da=D[Dpoly,#]&/@ys; A=Table[D[Dpoly,ys[[i]],ys[[j]]],{i,2},{j,2}];g=(Outer[Times,da,da]/Dpoly^2-A/Dpoly)/4;
q0=dp;qx=(A/.Thread[ys->p]).xs;qx0=q0+xs.(A/.Thread[ys->p]).xs/2;pD=p.da;
V=Factor[(qx0^2/2+(qx.ys)^2/4+pD^2/2)/Dpoly-(qx.Inverse[A].qx+p.A.p)/2];
V0=V/.Thread[vars->{0,0,1,1}];g0=g/.Thread[ys->p];u0={da[[2]],-da[[1]]}/.Thread[ys->p];norm=Sqrt[u0.g0.u0];u=Simplify[u0/norm];
h0=Table[D[V,vars[[i]],vars[[j]]],{i,4},{j,4}]/.Thread[vars->{0,0,1,1}];
tt=Table[D[V,x1,x1,ys[[i]]]*u[[1]]^2+2D[V,x1,x2,ys[[i]]]*u[[1]]u[[2]]+D[V,x2,x2,ys[[i]]]*u[[2]]^2,{i,2}]/.Thread[vars->{0,0,1,1}];
b=Simplify[-Inverse[h0[[3;;4,3;;4]]].tt/2];eff=FullSimplify[Series[V/.Thread[vars->Join[a*u,p+a^2*b]],{a,0,4}]];
gradser=FullSimplify[Series[Table[D[V,ys[[i]]],{i,2}]/.Thread[vars->Join[a*u,p+a^2*b]],{a,0,2}]];
<|"Vstar"->V0,"unitNull"->u,"massiveYshift"->b,"massiveRelaxedSeries"->eff,"massiveGradientThroughQuadratic"->gradser,"lambda"->Eigenvalues[Inverse[ArrayFlatten[{{g0,0*g0},{0*g0,g0}}]].h0/(2V0)]|>];
{check[3y1 y2(y1+y2)/2],check[y1(3y1^2+3y1 y2+y2^2)/2],check[y1 y2^2/2]}
