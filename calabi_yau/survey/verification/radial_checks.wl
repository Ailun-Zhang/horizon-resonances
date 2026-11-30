(* Wolfram Language check; load with Get. Real s,c; positive b,Q. *)
Clear[s,c,w,beta,kin,pot,pots];
f=(1+Exp[s])^-c;
linear=FullSimplify[D[f,{s,2}]-D[f,s]-c(c+1)f/(1+Exp[-s])^2,
  Assumptions->Element[{s,c},Reals]];
constraint=(1+beta)^2+kin-Exp[-2w]pot;
constraintDerivative=2(1+beta)(1+beta-Exp[-2w]pot)+2kin+
  Exp[-2w]pots+2beta Exp[-2w]pot-Exp[-2w]pots;
{linear,FullSimplify[constraintDerivative-2constraint]}
