ClearAll[xx1,xx2,yy1,yy2,vv,bb,aa]; 
cc={xx1,xx2,yy1,yy2};xx={xx1,xx2}; yy={yy1,yy2};
dn=yy1^3-2yy1 yy2^2+bb yy2^3;
da=D[dn,#]&/@yy;dm=Table[D[dn,yy[[i]],yy[[j]]],{i,2},{j,2}];
dnx=dn/.Thread[yy->xx]; dax=da/.Thread[yy->xx]; dmx=dm/.Thread[yy->xx];
p={1,0};qa={3vv,0};qz=(1+3vv^2)/(1-vv^2);pz=vv(3+vv^2)/(1-vv^2);
pd=p-pz xx;qd=qa+dmx.p-pz dax;qd0=qz+qa.xx+p.dax-pz dnx;
vp=(qd0^2/2+(qd.yy)^2/4+(pd.da)^2/2)/dn-(qd.Inverse[dm].qd+pd.dm.pd)/2+dn pz^2/2;
pt=Thread[cc->{0,0,1,0}];u={0,(1-vv^2)/(1+vv^2),0,-2vv/(1+vv^2)};
vstar=Factor[vp/.pt];h=Table[Factor[D[vp,cc[[i]],cc[[j]]]/.pt],{i,4},{j,4}];
tvec=Table[Factor[Sum[u[[j]]u[[k]] (D[vp,cc[[i]],cc[[j]],cc[[k]]]/.pt),{j,4},{k,4}]],{i,4}];
vcubic=Factor[tvec.u/6];
vquart=Factor[Coefficient[Normal[Series[vp/.Thread[cc->({0,0,1,0}+aa u)],{aa,0,4}]],aa,4]];
g0=DiagonalMatrix[{3/4,1,3/4,1}];hh=h+Outer[Times,g0.u,g0.u];
relax=Factor[tvec.Inverse[hh].tvec/8];
kap=Factor[(vquart-relax)/vstar];
{vstar,vcubic,Factor[h.u],kap,Factor[kap-(32-27bb^2)/96*((1-vv^2)/(1+vv^2))^3]}
