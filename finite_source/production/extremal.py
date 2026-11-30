"""Independent extremal stable-manifold amplitudes, full precision JSONL.

Uses homogeneous Hamilton--Jacobi series, rather than a k>0 extrapolation.
All outputs are relative to this file.  Requires python-flint in ./vendor.
"""
from pathlib import Path
import argparse
import json
import math
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'vendor'))
from flint import arb, arb_poly, ctx


def dec(x, digits=None):
    digits = ctx.dps if digits is None else digits
    return x.str(digits, radius=False)


WOLFRAM_VERIFICATION_CODE = r'''
(* Run in a Wolfram Language kernel. *)
Clear[xx,yy,a,b,c,d,e,h11,h30,h12,t];
vv=(Exp[2 Sqrt[3] yy] Cosh[2 Sqrt[2] xx]+Exp[-2 Sqrt[3] yy])/2;
ww=1+xx^2/2+yy^2+a xx^2 yy+b yy^3+c xx^4+d xx^2 yy^2+e yy^4;
r=Normal[Series[(ww^2+D[ww,xx]^2+D[ww,yy]^2-vv)/.{xx->t xx,yy->t yy},{t,0,4}]];
sol=First[Solve[Thread[Values[CoefficientRules[r,{xx,yy,t}]]==0],{a,b,c,d,e}]];
ww=ww/.sol;hh=xx+h11 xx yy+h30 xx^3+h12 xx yy^2;
rr=Normal[Series[(D[ww,xx]D[hh,xx]+D[ww,yy]D[hh,yy]-ww hh)/.{xx->t xx,yy->t yy},{t,0,3}]];
sh=First[Solve[Thread[Values[CoefficientRules[rr,{xx,yy,t}]]==0],{h11,h30,h12}]];
Print[{sol,sh,FullSimplify[h30/.sh]==277/750}];
Clear[aa,bb,cc,t,calc];
calc[eps_,wp_,ag_,tt_]:=Module[{w,sol},
 w=1+Exp[-2 t](aa[t]^2+bb[t]^2)/2+Exp[-4 t]cc[t]^2+3/5 Exp[-4 t]cc[t](aa[t]^2-bb[t]^2)+1/5 Exp[-3 t]aa[t]^3;
 sol=NDSolveValue[{aa'[t]==((w-1)aa[t]-6/5 Exp[-2 t]cc[t]aa[t]-3/5 Exp[-t]aa[t]^2)/w,
 bb'[t]==((w-1)bb[t]+6/5 Exp[-2 t]cc[t]bb[t])/w,cc'[t]==(2(w-1)cc[t]-3/5(aa[t]^2-bb[t]^2))/w,
 aa[0]==eps,bb[0]==eps,cc[0]==0},{aa,bb,cc},{t,0,tt},WorkingPrecision->wp,AccuracyGoal->ag,PrecisionGoal->ag,MaxSteps->Infinity];
 N[{sol[[1]][tt],sol[[2]][tt],sol[[3]][tt]},65]];
Print[AbsoluteTiming[calc[3/10,80,45,120]]];
Clear[s,xx,yy,pp,qq,rr,ivp,newton];
ivp[aa_?NumericQ,bb_?NumericQ,ll_Integer,wp_Integer,ag_Integer]:=Module[{wv,xv,yv,vxv,vyv,sol},
 wv=1+Exp[2 s]rr[s];xv=Exp[s]xx[s];yv=Exp[2 s]yy[s];
 vxv=Sqrt[2]Exp[2 Sqrt[3]yv]Sinh[2 Sqrt[2]xv];
 vyv=2 Sqrt[3](Exp[2 Sqrt[3]yv]Sinh[Sqrt[2]xv]^2+Sinh[2 Sqrt[3]yv]);
 sol=NDSolveValue[{xx'[s]==pp[s]/wv-xx[s],yy'[s]==qq[s]/wv-2yy[s],
 pp'[s]==-2pp[s]+Exp[-s]vxv/(2wv),qq'[s]==-3qq[s]+Exp[-2s]vyv/(2wv),
 rr'[s]==-2rr[s]+(pp[s]^2+Exp[2s]qq[s]^2)/wv,
 xx[-ll]==SetPrecision[aa,wp+10],yy[-ll]==SetPrecision[bb-ll*2 Sqrt[3]/5 aa^2,wp+10],
 pp[-ll]==SetPrecision[aa,wp+10],qq[-ll]==SetPrecision[2(bb-ll*2 Sqrt[3]/5 aa^2)+2 Sqrt[3]/5 aa^2,wp+10],
 rr[-ll]==SetPrecision[aa^2/2,wp+10]},{xx,yy,pp,qq,rr},{s,-ll,0},WorkingPrecision->wp,AccuracyGoal->ag,PrecisionGoal->ag,MaxSteps->Infinity];
 If[sol[[1]]["Domain"][[1,2]]<0,Return[$Failed]];Through[sol[0]]];
newton[sx_,sy_,ll_,wp_,ag_]:=Module[{p=N[{sx,sy},wp+10],h=10^-11,res,jj,history={}},
 Do[res=Take[ivp[p[[1]],p[[2]],ll,wp,ag],2]-{sx,sy};AppendTo[history,Max[Abs[res]]];
 If[Max[Abs[res]]<10^(-ag+4),Break[]];
 jj=Transpose[Table[(Take[ivp@@Join[p+h UnitVector[2,j],{ll,wp,ag}],2]-Take[ivp@@Join[p-h UnitVector[2,j],{ll,wp,ag}],2])/(2h),{j,2}]];
 p-=LinearSolve[jj,res],{8}];{p,history}];
Print[AbsoluteTiming[newton[3/10,0,30,80,28]]];
Print[AbsoluteTiming[newton[3/10,0,35,90,32]]];
Print[AbsoluteTiming[newton[6/25,9/50,35,90,32]]];
Clear[x,b,t,c30,c21,c12,c03];
v3=((1+b)^3+3x^2(1+b)+(1-x^3)^2/(1+b)^3+3x^4/(1+b))/2;
w3=1+3x^2/8+3b^2/4+c30 x^3+c21 x^2 b+c12 x b^2+c03 b^3;
rr=Normal[Series[(w3^2+4(1+b)^2/3 (D[w3,x]^2+D[w3,b]^2)-v3)/.{x->t x,b->t b},{t,0,3}]];
rules=First[Solve[Thread[Values[CoefficientRules[rr,{x,b,t}]]==0],{c30,c21,c12,c03}]];
Print[{rules,FullSimplify[c21/.rules]==0}];
'''

WOLFRAM_CHECKS = {
    'tool':'Wolfram Language 15.0 (local kernel)',
    'protected_symbolic_cubic':{'W_x3':'-1/8','W_xxy':'0','W_xyy':'0','W_y3':'-3/4','W_xxy_exactly_zero':True},
    'delayed_ode':{'epsilon':'0.3','working_precision':80,'accuracy_goal':45,'precision_goal':45,'minus_log_z_end':120,
        'A':['0.26529312334997014287000796311605801854013794056919509616949107611114679240077',
             '0.31410267281536149709221935012401360157838523375815024977674664762459465898718'],
        'wall_seconds':'3.0145599'},
    'exact_exponential_second_order_checks':[
        {'source':['0.3','0'],'log_z_start':-30,'working_precision':80,'accuracy_goal':28,
         'A':'0.31005940695317581180678245099382521948415635890971228161262092783496101513561',
         'B':'0.00505494212773965551685024239716836347318643579239328445704724120985794044362',
         'outer_residual':'4.7788996622550043566e-45','domain_reaches_outer':True,'wall_seconds':'6.7349804'},
        {'source':['0.3','0'],'log_z_start':-35,'working_precision':90,'accuracy_goal':32,
         'A':'0.31005940695317581180678244915151359507925184467857550380965905699966103938444',
         'B':'0.00505494212773965551685018603864436926312575910201324551366103721299849750562',
         'outer_residual':'4.7788996622550062527e-45','domain_reaches_outer':True,'wall_seconds':'15.2338576'},
        {'source':['0.24','0.18'],'log_z_start':-35,'working_precision':90,'accuracy_goal':32,
         'A':'0.21602003393065061934696719124334649169912931279048938791016435687159654841182',
         'B':'0.17737989833185282371659934462266338662898196132887255554360012554696989020389',
         'outer_residual':'4.5117312689897564521e-39','domain_reaches_outer':True,'wall_seconds':'16.0549677'}],
    'rejected_attempts':[
        'Delayed scaled flow at WP85 AG65 reached120second tool limit; no data accepted.',
        'Automatic FindRoot differentiation at very high precision reached60second tool limit; replaced with explicit finite-difference Jacobian.',
        'Exponential start log(z)=-40 WP100 AG38 produced NDSolve::nderr and invalid extrapolation; all resulting values rejected.',
        'Exponential start log(z)=-40 WP90 AG35 with stable force formula reached60second tool limit; no data accepted.'
    ],
    'reproduction_code':WOLFRAM_VERIFICATION_CODE
}


def homogeneous_derivatives(p, degree):
    da = p.derivative()
    db = degree * p - da.left_shift(1)
    return da, db


def potential_homogeneous(model, n):
    a = [arb(0) for _ in range(n + 1)]
    if model == 'exponential':
        # Coordinates a=sqrt(2)*x, b=sqrt(3)*y.
        for i in range(0, n + 1, 2):
            j = n - i
            a[i] = arb(2) ** n / (2 * math.factorial(i) * math.factorial(j))
            if i == 0:
                a[i] += arb(-2) ** n / (2 * math.factorial(n))
    elif model == 'protected':
        # Coordinates a=x, b=y-1.
        for i in (0, 2, 3, 4, 6):
            if i > n:
                continue
            j = n-i
            if i == 0:
                a[i] = (arb(math.comb(3,j) if j <= 3 else 0) + (-1)**j*math.comb(j+2,2))/2
            if i == 2 and j <= 1:
                a[i] = arb(3)/2
            if i == 3:
                a[i] = -arb((-1)**j*math.comb(j+2,2))
            if i == 4:
                a[i] = arb(3)*(-1)**j/2
            if i == 6:
                a[i] = arb((-1)**j*math.comb(j+2,2))/2
    else:
        raise ValueError(model)
    return arb_poly(a)


def stable_series(model, order):
    """Return W and H with dH/dlog(z)=H, H=a+O(phi^2)."""
    z = arb_poly([])
    if model == 'exponential':
        metric = [(0, arb(2), arb(3))]
        w2 = arb_poly([arb(1)/3, 0, arb(1)/4])
    elif model == 'protected':
        metric = [(s, arb(c)*4/3, arb(c)*4/3) for s,c in ((0,1),(1,2),(2,1))]
        w2 = arb_poly([arb(3)/4, 0, arb(3)/8])
    else:
        raise ValueError(model)
    W = [arb_poly([1]), z, w2]
    WD = [homogeneous_derivatives(p,n) for n,p in enumerate(W)]
    for n in range(3,order+2):
        rhs = potential_homogeneous(model,n)
        for p in range(2,n-1):
            rhs -= W[p]*W[n-p]
        for s,ga,gb in metric:
            total=n+2-s
            for p in range(2,total-1):
                q=total-p
                if p>=n or q>=n:
                    continue
                rhs -= ga*WD[p][0]*WD[q][0] + gb*WD[p][1]*WD[q][1]
        W.append(arb_poly([rhs[i]/(2*(1+i+2*(n-i))) for i in range(n+1)]))
        WD.append(homogeneous_derivatives(W[-1],n))
    H = [z, arb_poly([0,1])]
    HD = [homogeneous_derivatives(p,n) for n,p in enumerate(H)]
    for n in range(2,order+1):
        rhs=z
        for p in range(2,n):
            rhs += W[p]*H[n-p]
        for s,ga,gb in metric:
            total=n+2-s
            for p in range(2,total):
                q=total-p
                if q<1 or q>=n:
                    continue
                rhs -= ga*WD[p][0]*HD[q][0] + gb*WD[p][1]*HD[q][1]
        H.append(arb_poly([rhs[i]/(i+2*(n-i)-1) for i in range(n+1)]))
        HD.append(homogeneous_derivatives(H[-1],n))
    return W,H


def evaluate_homogeneous(polynomials, a, b, order=None):
    order = len(polynomials)-1 if order is None else order
    # Direct homogeneous Horner avoids dividing by b on the source axis.
    out=arb(0)
    ap=[arb(1)]
    bp=[arb(1)]
    for _ in range(order):
        ap.append(ap[-1]*a)
        bp.append(bp[-1]*b)
    for n in range(order+1):
        p=polynomials[n]
        out += sum((p[i]*ap[i]*bp[n-i] for i in range(n+1)), arb(0))
    return out


def append_json(path, record):
    signature=('model','epsilon','direction','series_order','working_decimal_precision')
    if path.exists():
        for line in path.read_text(encoding='utf-8').splitlines():
            try:
                old=json.loads(line)
            except json.JSONDecodeError:
                continue
            if all(old.get(k)==record.get(k) for k in signature):
                return
    with open(path,'a',encoding='utf-8') as f:
        f.write(json.dumps(record,ensure_ascii=False)+'\n')
        f.flush()


def run_bivariate(model, order=100, dps=110, output=True):
    ctx.dps=dps
    start=time.time()
    W,H=stable_series(model,order)
    print(model,'series generated',round(time.time()-start,3),'s',flush=True)
    records=[]
    if model=='exponential':
        sources=[(eps,d) for d in ('axis','generic') for eps in ('0.02','0.04','0.08','0.12','0.16','0.2','0.3')]
    else:
        sources=[(eps,'axis') for eps in ('0.05','0.15','0.3')]
    for eps,direction in sources:
        e=arb(eps)
        if model=='exponential':
            sx=e if direction=='axis' else e*4/5
            sy=arb(0) if direction=='axis' else e*3/5
            a,b=arb(2).sqrt()*sx,arb(3).sqrt()*sy
            scale=1/arb(2).sqrt()
        else:
            sx,sy=e,arb(1)
            a,b=e,arb(0)
            scale=arb(3).sqrt()/2
        orders=sorted(set([order//2,order*3//4,order-10,order]))
        amplitudes=[evaluate_homogeneous(H,a,b,n)*scale for n in orders]
        A=amplitudes[-1]
        C=-arb(16)/75*A**4 if model=='exponential' else arb(0)
        rec={'model':model,'epsilon':eps,'direction':direction,'source':[dec(sx),dec(sy)],
             'A':[dec(A)],'C_predicted':dec(C),'method':'independent extremal Hamilton-Jacobi amplitude series',
             'series_order':order,'working_decimal_precision':dps,
             'truncation_orders':orders,'truncation_amplitudes':[dec(v) for v in amplitudes],
             'truncation_last_difference':dec(abs(amplitudes[-1]-amplitudes[-2])),
             'rounding_radius':dec(A.rad()),'mass_extremal':dec(evaluate_homogeneous(W,a,b,order))}
        if model=='exponential' and direction=='axis':
            rec['cubic_series_coefficient_estimate']=dec((A-e)/e**3)
            rec['A_cubic']=dec(e+arb(277)/750*e**3)
        records.append(rec)
        if output:
            append_json(ROOT/'extremal_results.jsonl',rec)
        print(json.dumps(rec),flush=True)
    return records,W,H


def add_monomial(out,key,value):
    out[key]=out.get(key,arb(0))+value


def delayed_series(order, component):
    # H PDE: grad(w).grad(H)=w H.  w_2=(x1^2+x2^2)/2+y^2.
    w2=[((2,0,0),arb(1)/2),((0,2,0),arb(1)/2),((0,0,2),arb(1))]
    w3=[((2,0,1),arb(3)/5),((0,2,1),-arb(3)/5),((3,0,0),arb(1)/5)]
    first=[0,0,0]
    first[component]=1
    H=[{}, {tuple(first):arb(1)}]
    for n in range(2,order+1):
        rhs={}
        for poly,delta in ((w2,2),(w3,3)):
            if n-delta<1:
                continue
            for p,a in poly:
                for q,b in H[n-delta].items():
                    add_monomial(rhs,tuple(p[i]+q[i] for i in range(3)),a*b)
        for p,a in w3:
            for d in range(3):
                if p[d]==0:
                    continue
                for q,b in H[n-1].items():
                    if q[d]==0:
                        continue
                    key=tuple(p[i]+q[i]-(2 if i==d else 0) for i in range(3))
                    add_monomial(rhs,key,-a*b*p[d]*q[d])
        H.append({p:c/(p[0]+p[1]+2*p[2]-1) for p,c in rhs.items() if not c.is_zero()})
    return H


def run_delayed(order=100,dps=110,output=True):
    ctx.dps=dps
    start=time.time()
    H=[delayed_series(order,d) for d in (0,1)]
    print('delayed series generated',round(time.time()-start,3),'s',flush=True)
    records=[]
    for eps in ('0.05','0.1','0.15','0.2','0.3'):
        e=arb(eps)
        orders=sorted(set([order//2,order*3//4,order-10,order]))
        partial=[]
        for N in orders:
            partial.append([sum((sum((c for p,c in hd[n].items() if p[2]==0),arb(0))*e**n for n in range(1,N+1)),arb(0)) for hd in H])
        A=partial[-1]
        resonance=arb(3)/5*(A[0]**2-A[1]**2)
        C=-arb(4)/9*resonance**2
        rec={'model':'delayed','epsilon':eps,'direction':'diagonal','source':[dec(e),dec(e),'0'],
             'A':[dec(a) for a in A],'Gamma_AA':[dec(resonance)],'C_predicted':dec(C),
             'C_leading':dec(-arb(4)/9*(6*arb(3)/5*arb(1)/5)**2*e**6),
             'method':'independent extremal exact polynomial Hamilton-Jacobi amplitude series',
             'series_order':order,'working_decimal_precision':dps,'truncation_orders':orders,
             'truncation_amplitudes':[[dec(a) for a in pair] for pair in partial],
             'truncation_last_difference':[dec(abs(partial[-1][i]-partial[-2][i])) for i in (0,1)],
             'rounding_radius':[dec(a.rad()) for a in A],
             'mass_extremal':dec(1+e**2+arb(1)/5*e**3)}
        records.append(rec)
        if output:
            append_json(ROOT/'extremal_results.jsonl',rec)
        print(json.dumps(rec),flush=True)
    return records,H


def bivariate_differentiated(polys,axis):
    out=[]
    for n in range(1,len(polys)):
        out.append(homogeneous_derivatives(polys[n],n)[axis])
    return out


def validate(order=140,dps=150):
    ctx.dps=dps
    old=[json.loads(s) for s in (ROOT/'extremal_results.jsonl').read_text().splitlines()]
    results=[]
    for model in ('exponential','protected'):
        W,H=stable_series(model,order)
        Wa,Wb=[bivariate_differentiated(W,d) for d in (0,1)]
        Ha,Hb=[bivariate_differentiated(H,d) for d in (0,1)]
        for rec in (r for r in old if r['model']==model):
            e=arb(rec['epsilon'])
            if model=='exponential':
                a,b=(arb(2).sqrt()*e,arb(0)) if rec['direction']=='axis' else (arb(2).sqrt()*e*4/5,arb(3).sqrt()*e*3/5)
                scale=1/arb(2).sqrt()
                ga,gb=arb(2),arb(3)
                v=((2*b).exp()*(2*a).cosh()+(-2*b).exp())/2
            else:
                a,b=e,arb(0)
                scale=arb(3).sqrt()/2
                ga=gb=arb(4)/3*(1+b)**2
                y=1+b
                v=(y**3+3*a**2*y+(1-a**3)**2/y**3+3*a**4/y)/2
            w,wa,wb,h,ha,hb=[evaluate_homogeneous(p,a,b) for p in (W,Wa,Wb,H,Ha,Hb)]
            A=h*scale
            results.append({'model':model,'epsilon':rec['epsilon'],'direction':rec['direction'],
                            'A_140':[dec(A,100)],'A_difference_100_140':[dec(abs(A-arb(rec['A'][0])),100)],
                            'Hamilton_Jacobi_residual':dec(abs(v-w*w-ga*wa*wa-gb*wb*wb),100),
                            'amplitude_PDE_residual':dec(abs(ga*wa*ha+gb*wb*hb-w*h),100)})
    Hs=[delayed_series(order,d) for d in (0,1)]
    for rec in (r for r in old if r['model']=='delayed'):
        e=arb(rec['epsilon'])
        A=[sum((sum((c for p,c in H[n].items() if p[2]==0),arb(0))*e**n for n in range(1,order+1)),arb(0)) for H in Hs]
        results.append({'model':'delayed','epsilon':rec['epsilon'],'direction':'diagonal','A_140':[dec(a,100) for a in A],
                        'A_difference_100_140':[dec(abs(A[i]-arb(rec['A'][i])),100) for i in (0,1)],
                        'Hamilton_Jacobi_residual':'0 (exact input polynomial identity)'})
    data={'date':'2026-11-03','baseline_order':100,'baseline_dps':110,'validation_order':order,'validation_dps':dps,
          'formal_certificate':False,'interpretation':'Arithmetic intervals enclose finite polynomial evaluation only. Truncation errors are convergence estimates, not rigorous infinite-series tail bounds.',
          'symbolic_Wolfram':{'W_cubic_xxy':'2 Sqrt[3]/5','W_quartic_x4':'181/3000','H_x3':'277/750','H_xy':'-2 Sqrt[3]/5','H_xyy':'29/175','coefficient_equality_277_750':True},
          'independent_Wolfram_checks':WOLFRAM_CHECKS,
          'records':results}
    (ROOT/'extremal_validation.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    print(json.dumps(data),flush=True)
    return data


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--model',choices=['exponential','protected','delayed','all','both'],default='all')
    parser.add_argument('--order',type=int,default=100)
    parser.add_argument('--dps',type=int,default=110)
    parser.add_argument('--no-output',action='store_true')
    parser.add_argument('--validate',action='store_true')
    parser.add_argument('--wolfram-code',action='store_true')
    args=parser.parse_args()
    if args.wolfram_code:
        print(WOLFRAM_VERIFICATION_CODE)
        sys.exit(0)
    if args.validate:
        validate(args.order,args.dps)
        sys.exit(0)
    for model in (['exponential','protected','delayed'] if args.model=='all' else ['exponential','protected'] if args.model=='both' else [args.model]):
        if model=='delayed':
            run_delayed(args.order,args.dps,not args.no_output)
        else:
            run_bivariate(model,args.order,args.dps,not args.no_output)
