(* Numerical-consistency audit. Inputs are transcriptions of manuscript formulae;
   read-only records are compared independently. Exports remain in audit work. *)
auditRoot = DirectoryName[$InputFileName];
v = (y^3 p0^2 + 3 y (p1-x p0)^2 + (q0+x q1+lam(3x^2 p1-x^3 p0))^2/y^3 + (q1+lam(6x p1-3x^2 p0))^2/(3y))/2;
pt = {x->0,y->1};
grad0 = D[v,#]& /@ {x,y} /. pt;
gradExpected = {q1(q0+2lam p1)-3p0 p1,(9(p0^2+p1^2-q0^2)-q1^2)/6};
mass0 = Table[D[v,aa,bb],{aa,{x,y}},{bb,{x,y}}] /. pt;
massExpected = {{3p0^2+12lam^2 p1^2+6lam p1 q0-2lam p0 q1+q1^2,-3p0 p1-2lam p1 q1-3q0 q1},{-3p0 p1-2lam p1 q1-3q0 q1,3p0^2+6q0^2+q1^2/3}};
shiftResidual = Together[(v /. {x->x+a,p1->p1+a p0,q1->q1-6lam a p1-3lam a^2 p0,q0->q0-a q1+3lam a^2 p1+lam a^3 p0})-v];
scaleResidual = FullSimplify[(v /. {x->sigma x,y->sigma y,q0->sigma^(3/2) q0,q1->sigma^(1/2) q1,p0->sigma^(-3/2) p0,p1->sigma^(-1/2) p1})-v,Assumptions->sigma>0];
d0d4H = FullSimplify[2 mass0/(3(v /.pt)) /. {p1->1,q0->sgn,p0->0,q1->0},Assumptions->sgn^2==1];
d0d6Ordinary = FullSimplify[(D[v,x,x,y] /.pt /. {p1->0,q0->1,p0->1,q1->0})(2/Sqrt[3])^3/20];
quarticRaw = (ss^2/2+cc^2/6+cc^3/12) aa^2+cc^2(1-cc)bb/16;
quarticExchange = (ss^2/2+cc^2/6) aa^2+cc^2 bb/16;
quarticResidual = Factor[quarticRaw-quarticExchange-cc^3(aa^2/12-bb/16)];
quinticProjectionResidual = FullSimplify[(-beta/2)(2/Sqrt[3])^3/(20*2)-(-beta/(30 Sqrt[3]))];
gamma = (9-Sqrt[33])/15;
hMinus = (15+Sqrt[33]-Sqrt[282+22Sqrt[33]])/6;
hPlus = (15+Sqrt[33]+Sqrt[282+22Sqrt[33]])/6;
hList = {2,2,6,(7-Sqrt[33])/3,hMinus,hPlus};
hRecord = {{20/9-2Sqrt[33]/9,4Sqrt[2]/9+4Sqrt[66]/27,0,0,0,0},{2Sqrt[2]/3+2Sqrt[66]/9,25/9+5Sqrt[33]/9,0,0,0,0},{0,0,2,0,0,0},{0,0,0,2,0,0},{0,0,0,0,6,0},{0,0,0,0,0,(7-Sqrt[33])/3}};
cList = ((Sqrt[1+4#]-1)/2)& /@ hList;
results = <|
 "assumptions"->"Real charges and lambda, y>0, sigma>0; D0D4 sign=+/-1; all square roots principal positive; corrected radial continuation mu,nu real with mu^2+nu^2>0.",
 "EMCSGradientResidual"->Simplify[grad0-gradExpected],
 "EMCSHessianResidual"->Simplify[mass0-massExpected],
 "EMCSShiftResidual"->shiftResidual,
 "EMCSScaleResidual"->scaleResidual,
 "D0D4HessianResidual"->FullSimplify[d0d4H-DiagonalMatrix[{4lam^2+2sgn lam,2}],Assumptions->sgn^2==1],
 "D0D6OrdinaryProjection"->ToString[d0d6Ordinary,InputForm],
 "EMCSEliminationPolynomialRoots"->ToString[Solve[(lam^2-1)(4lam^2-9)==0,lam,Reals],InputForm],
 "QuarticSubtractionResidual"->quarticResidual,
 "QuinticGammaNormalizationResidual"->quinticProjectionResidual,
 "CounterexampleCharacteristicResidual"->FullSimplify[CharacteristicPolynomial[hRecord,h]-Product[h-hList[[j]],{j,6}]],
 "CounterexampleGamma50Digits"->ToString[N[gamma,50],InputForm],
 "CounterexamplePositiveHessian"->FullSimplify[And@@Thread[hList>0]],
 "CounterexampleExponents40Digits"->(ToString[N[#,40],InputForm]& /@ cList),
 "CounterexampleBelowOneCount"->Count[N[cList,40],a_ /; 0<a<1],
 "AlphaFastDerivativeStrictNegative"->FullSimplify[-15(3mu^2+nu^2)/(2(mu^2+nu^2))<0,Assumptions->Element[{mu,nu},Reals]&&mu^2+nu^2>0]
|>;
Export[auditRoot<>"selection_recompute_results.json",results,"RawJSON"];
results
