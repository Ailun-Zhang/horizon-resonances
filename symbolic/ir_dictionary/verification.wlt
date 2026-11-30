(* Exact checks for REPORT.md. G4=1; Q>0, k>0, theta>0.
   Integer-resonance claims use m,n in positive integers.
   Generic c avoids integer and half-integer singular limits. *)
ClearAll[rr, rt, slope, c, n, m, d, k, Q, gam, a, th, b, norm];
rr[c_] := Gamma[-c-1/2] Gamma[c+1]/(2^(2c+1) Gamma[-c] Gamma[c+1/2]);
rt[c_] := Tan[Pi c] Gamma[c+1]^2/(2^(2c+1)(c+1/2) Gamma[c+1/2]^2);
slope[n_] := 4^n/((2n+1) Binomial[2n,n]^2);
b[d_] := Gamma[d]/(Sqrt[Pi] Gamma[d-1/2]);
norm[d_] := (2d-1)b[d];

VerificationTest[FullSimplify[FunctionExpand[rr[c]/rt[c]], Assumptions -> 0<c<1/2],1,TestID->"kernel-reflection"]
VerificationTest[FullSimplify[Pi Gamma[n+1]^2/(2^(2n+1)(n+1/2)Gamma[n+1/2]^2)-slope[n],Assumptions->Element[n,Integers]&&n>=0],0,TestID->"general-integer-slope"]
VerificationTest[FullSimplify[Normal[Series[rt[c],{c,0,2}]]-c-(-2+Log[4])c^2],0,TestID->"small-c"]
VerificationTest[Coefficient[Normal[Series[rt[2+d],{d,0,1}]],d],4/45,TestID->"Rprime-2"]
VerificationTest[Residue[-25Q gam^2(2c+1)rt[c]/(2(6-c(c+1))^2),{c,2}],-2Q gam^2/9,TestID->"fast-response-residue"]
VerificationTest[Residue[5Q gam^2(10-3c(c+1))/(6c(c+1)(6-c(c+1))),{c,2}],2Q gam^2/9,TestID->"analytic-counter-residue"]
VerificationTest[FullSimplify[Limit[-2Q gam^2 k^5(k^(2d)-1)/(9d),d->0],Assumptions->k>0],-4Q gam^2 k^5 Log[k]/9,TestID->"cancelled-pole-log"]
VerificationTest[FullSimplify[(4m+1)slope[2m]-(4^m/Binomial[4m,2m])^2,Assumptions->Element[m,Integers]&&m>=1],0,TestID->"general-fast-channel"]
VerificationTest[Table[(4^m/Binomial[4m,2m])^2,{m,1,4}],{4/9,64/1225,256/53361,16384/41409225},TestID->"fast-channel-values"]
VerificationTest[Table[Sign[rt[c]],{c,{1/4,3/4,5/4,7/4,9/4,11/4}}],{1,-1,1,-1,1,-1},TestID->"sign-intervals"]
VerificationTest[Table[Residue[rt[c],{c,n+1/2}],{n,0,2}],{-1/16,-9/512,-75/16384},TestID->"half-integer-residues"]
VerificationTest[Table[-(2n+2)Residue[rt[c],{c,n+1/2}],{n,0,2}],{1/8,9/128,225/8192},TestID->"half-integer-free-energy-logs"]
VerificationTest[FullSimplify[-2Pi Q D[-Q(2c+1)rr[c]a^2 th^(2c+1)/2,th]-Pi Q^2(2c+1)^2 rr[c]a^2 th^(2c),Assumptions->th>0],0,TestID->"entropy-derivative"]
VerificationTest[FullSimplify[D[Log[k Sqrt[1-k^2]/(1+k)^2],k]-(1-2k)/(k(1-k^2)),Assumptions->0<k<1/2],0,TestID->"physical-temperature-map"]
VerificationTest[FullSimplify[2Pi Q^2(1+k)/(1-k) a+D[Pi Q^2(1+k)/(1-k),k]2a k(1-k^2)/(1-2k)-2Pi Q^2(1+k)/(1-k)a/(1-2k)],0,TestID->"fixed-T-area-conversion"]
VerificationTest[FullSimplify[b[c+1]2^(-2c-1)Sqrt[Pi]Gamma[-c-1/2]/Gamma[-c]/rr[c],Assumptions->0<c<1/2],1,TestID->"thermal-CFT-integral-normalization"]
VerificationTest[FullSimplify[-Gamma[c+1]^2/Gamma[-c]^2 Gamma[-2c]/Gamma[2c+2]2^(2c+1)/rr[c],Assumptions->0<c<1/2],1,TestID->"Berenstein-Mancilla-kernel"]
VerificationTest[{norm[2],norm[3]},{6/Pi,40/(3Pi)},TestID->"two-point-normalizations"]
VerificationTest[FullSimplify[b[2]^2 b[3] Sqrt[Pi]/2 Gamma[3]Gamma[1/2]Gamma[3/2]^2/(Gamma[2]^2 Gamma[3])],4/(3Pi),TestID->"Witten-D223"]
VerificationTest[FullSimplify[-10(4/(3Pi))/norm[3]],-1,TestID->"raised-OPE-vs-Gamma"]
VerificationTest[FullSimplify[D[k^2 D[k^2 Log[k],k],k]-6k^2 Log[k],Assumptions->k>0],5k^2,TestID->"extremal-resonant-forcing"]
