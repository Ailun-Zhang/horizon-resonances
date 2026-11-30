(* Local exact coefficient audit. Assumptions: Q>0, 0<k<1/2,
   u>=k>0, t>1, real fields and couplings; canonical G=identity.
   Gaunt checks use nonnegative integer degrees 0..5. *)
Begin["NumberAudit`"];
ClearAll["NumberAudit`*"];
checks=<||>; values=<||>;
lc[f_,c_]:=D[(u^2-k^2)D[f,u],u]-c(c+1)f;
lt[f_,c_]:=D[(t^2-1)D[f,t],t]-c(c+1)f;
w=1+x^2/2+y^2+gam y x^2;
v=Expand[w^2+D[w,x]^2+D[w,y]^2];
checks["normalform20"]=Simplify[(D[v,y,x,x]/. {x->0,y->0})-20gam];
checks["normalformmasses"]=Simplify[(Table[D[v,i,j]/2,{i,{x,y}},{j,{x,y}}]/.{x->0,y->0})-DiagonalMatrix[{2,6}]];
yy=2(3u^2-k^2)Log[(u+k)/(1+k)]/15-k(u-1)(6k^2+k u+k+18u)/(15(k^2-3));
checks["Y_equation"]=FullSimplify[lc[yy,2]-2u^2,Assumptions->u>k>0];
checks["Y_boundary"]=Simplify[yy/.u->1];
(* Log coefficient by exact polynomial endpoint primitive. *)
j=Integrate[u^2*2(3u^2-k^2)/15,u];
values["Y_moment_log"]=Expand[(j/.u->-k)-(j/.u->k)];
checks["Y_moment_log"]=Simplify[values["Y_moment_log"]+16k^5/225];
ys=(t^2-1/3)Log[t+1]+7t^2/6-t-4/9;
checks["inner_fast_core"]=FullSimplify[lt[ys,2]-5t^2,Assumptions->t>1];
checks["inner_slow_polynomial"]=Expand[lt[t^2-1,1]-4t^2];
values["inner_fast_tail"]=Coefficient[Normal[Series[ys/.t->1/z,{z,0,3}]],z,3];
theta=k Sqrt[1-k^2]/(1+k)^2;
checks["temperature_derivative"]=FullSimplify[D[Log[theta],k]-(1-2k)/(k(1-k^2)),Assumptions->0<k<1/2];
a[c_]:=Binomial[2c,c]/2^c;
h[c_]:=Expand[k^c LegendreP[c,u/k]/a[c]];
f={u^2,u*(3u^2-k^2)/(3-k^2),((3u^2-k^2)/(3-k^2))^2};
kmat=Table[Simplify[-a[c]^2/(2k^(2c+1))Integrate[f[[i]]h[c],{u,-k,k}]Integrate[f[[j]]h[c],{u,-k,k}]],{c,1,2},{i,1,3},{j,1,3}];
expected={{{0,0,0},{0,-32k^7/(225(3-k^2)^2),0},{0,0,0}},{{-8k^5/225,0,-32k^7/(525(3-k^2)^2)},{0,0,0},{-32k^7/(525(3-k^2)^2),0,-128k^9/(1225(3-k^2)^4)}}};
checks["all_exchange_entries"]=FullSimplify[kmat-expected];
values["pure_c2_F_log"]=Simplify[(9/8)Limit[kmat[[2,3,3]]/k^9,k->0]];
gaunt[m_,n_,c_]:=If[OddQ[m+n+c]||c<Abs[m-n]||c>m+n,0,With[{s=(m+n+c)/2},2(s!)^2/(2s+1)! Times@@Table[(2s-2j)!/((s-j)!)^2,{j,{m,n,c}}]]];
checks["gaunt_0_to_5"]=DeleteDuplicates[Flatten[Table[Integrate[LegendreP[m,u]LegendreP[n,u]LegendreP[c,u],{u,-1,1}]-gaunt[m,n,c],{m,0,5},{n,0,5},{c,0,5}]]];
ve=(Exp[2Sqrt[3]y]Cosh[2Sqrt[2]x]+Exp[-2Sqrt[3]y])/2;
jet=Normal[Series[Normal[Series[ve,{x,0,6}]],{y,0,3}]];
values["exp_parameters"]={Coefficient[Coefficient[jet,x,2],y]/10,Coefficient[Coefficient[jet,x,4],y,0],Coefficient[Coefficient[jet,x,2],y,2],Coefficient[Coefficient[jet,x,4],y],Coefficient[Coefficient[jet,x,0],y,3],Coefficient[Coefficient[jet,x,6],y,0]};
a3=(3-2v4+7gam^2)/10;
values["a3_and_F_coeffs"]=Simplify[{a3,-4gam^2/9,16gam^3/9,-16gam^2 a3/9}/.{gam->2Sqrt[3]/5,v4->4/3}];
fcoef=-4Q p2 th^5 Log[th]/9;
ss=-2Pi Q D[fcoef,th]; mm=fcoef+th ss/(2Pi Q);
values["entropy_log"]=Simplify[Coefficient[ss,Log[th]]];
values["mass_log"]=Simplify[Coefficient[mm,Log[th]]];
values["quantum_prefactor_conditional"]=N[(27/(8Pi))^(1/4),30];
vectors={{1,1,-1},{1,-1,1},{-1,1,1},{-1,-1,-1}};
checks["tetra_sum"]=Total[vectors];
checks["tetra_gram"]=vectors.Transpose[vectors]-(4IdentityMatrix[4]-ConstantArray[1,{4,4}]);
phi=1/Sqrt[4kap Log[Q/r]];
checks["marginal_tidal"]=FullSimplify[D[phi,r]^2-1/(16kap r^2 Log[Q/r]^3),Assumptions->Q>r>0&&kap>0];
checks["marginal_heat_capacity"]=FullSimplify[T D[Pi Q^2/(16kap Log[Tstar/T]^2),T]-Pi Q^2/(8kap Log[Tstar/T]^3),Assumptions->Tstar>T>0&&kap>0];
out=<|"checks"->Map[ToString[#,InputForm]&,checks],"values"->Map[ToString[#,InputForm]&,values],"assumptions"->"Q>0; 0<k<1/2; u>=k>0; t>1; real canonical fields; Gaunt indices 0..5; kap>0; Tstar>T>0; quantum prefactor drops log reference-scale ratio."|>;
Export[FileNameJoin[{DirectoryName[$InputFileName],"parent_wolfram_results.json"}],out,"RawJSON"];
End[];
NumberAudit`out
