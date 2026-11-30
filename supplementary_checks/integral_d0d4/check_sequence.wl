(* Exact Wolfram check for the independent bicubic shape equation, size and decay data.
   Run with wolframscript -file check_sequence.wl in this folder. *)
ClearAll[u,v,t,r];
Module[{xy,vol,pg,pr,shape,dd,db,xb,station,rat,p1,qb,z,den,lim,rep,tt,qq,ll,vrep,rr,zd,ex},
 xy={u,v}; vol=3u v (u+v)/2; pg={1,-r};
 pr=pg.Grad[vol,xy]; dd=Table[D[vol,i,j],{i,xy},{j,xy}];
 shape=pr^2-vol pg.dd.pg;
 db=vol/.{u->1,v->t}; xb=shape/.{u->1,v->t};
 station=Factor[3db D[xb,t]-4xb D[db,t]];
 rat=r/.First[Solve[Factor[station/(t+r)]==0,r]];
 p1=Factor[pr/.{u->1,v->t,r->rat}];
 qb=PowerExpand[Sqrt[Factor[xb/.r->rat]/3]];
 z=p1/qb;
 den=Factor[{1,r}.Grad[vol,xy]/.{u->1,v->t,r->rat}];
 lim=FullSimplify[{D[rat,t],D[z,t],3qb/den}/.t->1];
 tt=(Sqrt[17]-1)/4; rep={u->1,v->tt,r->3/4};
 qq=FullSimplify[Sqrt[64shape/3]/.rep]; ll=Sqrt[1440/qq];
 zd=FullSimplify[8pr/.rep]/qq; rr=3qq/FullSimplify[8{1,r}.Grad[vol,xy]/.rep];
 vrep=2ll qq^2/(vol/.rep);
 ex={(Sqrt[4+5zd^2]+zd)/2-1,(Sqrt[4+5zd^2]-zd)/2,1,(Sqrt[15-6zd^2]-1)/2};
 Print[{station,lim,FullSimplify[(qq^2)],N[{ll,tt ll,ll^3(vol/.rep),Sqrt[vrep],zd,ex,rr,4rr/(3+rr)},18]}]
];
