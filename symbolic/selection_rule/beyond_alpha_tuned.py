"""Bounded fixed-cubic search: first-order i epsilon correction at the counterexample.

Fix the cubic and q2=1. Vary y1,y2,q1,p0 and impose both critical equations,
h(x3)=2 and the continued h(y2)=6 through first order. Exact algebraic jets.
Importing beyond_counterexample also reruns its exact baseline verification.
"""
import json
from pathlib import Path
from beyond_counterexample import (J,C,K,zero,one,fld,expr,cubic,dcubic,ddcubic,
    inverse_metric,q1,p0,value,hh,gdiag)
ROOT=Path(__file__).resolve().parent
cache={}
def evaluate(direction):
    key=tuple(direction)
    if key in cache:return cache[key]
    xx=[J([0,direction[j]])for j in range(3)]
    yy=[J([1 if j==0 else 0,direction[j+3]])for j in range(3)]
    ep=J([0,direction[6]]); qj=J([q1,direction[7]]); pj=J([p0,direction[8]])
    dd=cubic(yy);da=dcubic(yy);dab=ddcubic(yy);E=8*dd-4*ep
    gg=[[16*da[i]*da[j]/E**2-2*dab[i][j]/E for j in range(3)]for i in range(3)]
    gi=inverse_metric(gg)
    tt=[C(xx[j],yy[j])for j in range(3)]
    ww=C(qj)*tt[0]+tt[1]-C(pj)*cubic(tt)-C(0,2*ep*pj)
    wa=[C(qj if j==0 else 1 if j==1 else 0)-C(pj)*dcubic(tt)[j]for j in range(3)]
    ff=[wa[j]+C(0,4*da[j]/E)*ww for j in range(3)]
    pot=ww*ww.conj()
    for i in range(3):
        for j in range(3):pot=pot+ff[i]*ff[j].conj()*C(gi[i][j])
    assert all(v==zero for v in pot.im.a)
    cache[key]=(pot.re/E,gg)
    return cache[key]
axes=[[int(i==j)for j in range(9)]for i in range(9)]
def add(a,b,sign=1):return [x+sign*y for x,y in zip(a,b)]
def constraints(k):
    direc=axes[k]; pv,pg=evaluate(direc)
    grads=[]
    for i in [3,4]:
        vi=evaluate(axes[i])[0]
        grads.append(evaluate(add(direc,axes[i]))[0].a[2]-pv.a[2]-vi.a[2])
    shifts=[]
    for i,hi in [(2,2),(4,6)]:
        raw=evaluate(add(direc,axes[i]))[0].a[3]+evaluate(add(direc,axes[i],-1))[0].a[3]-2*pv.a[3]
        shifts.append(raw/(2*value*gdiag[i])-hi*(pv.a[1]/value+pg[i%3][i%3].a[1]/gdiag[i]))
    return grads+shifts
cols=[constraints(k)for k in [3,4,7,8]]
forcing=constraints(6)
A=[[cols[j][i]for j in range(4)]for i in range(4)]
aug=[A[i]+[forcing[i]]for i in range(4)]
transform=[[one if i==j else zero for j in range(4)]for i in range(4)]
pivots=[]; row=0
for col in range(4):
    found=next((j for j in range(row,4)if aug[j][col]!=zero),None)
    if found is None:continue
    aug[row],aug[found]=aug[found],aug[row]
    transform[row],transform[found]=transform[found],transform[row]
    scale=aug[row][col]
    aug[row]=[z/scale for z in aug[row]]
    transform[row]=[z/scale for z in transform[row]]
    for j in range(4):
        if j==row:continue
        multiplier=aug[j][col]
        aug[j]=[x-multiplier*y for x,y in zip(aug[j],aug[row])]
        transform[j]=[x-multiplier*y for x,y in zip(transform[j],transform[row])]
    pivots.append(col);row+=1
obstruct=[i for i in range(4)if all(aug[i][j]==zero for j in range(4))and aug[i][4]!=zero]
out={'method':'Exact QQ(sqrt(2),sqrt(33)) Taylor jets; cubic fixed; all charges fixed except q1,p0',
     'unknowns':['dy1/deps','dy2/deps','dq1/deps','dp0/deps'],
     'constraints':['d(gradient_y1)/deps','d(gradient_y2)/deps','d(h_x3)/deps','d(h_y2)/deps'],
     'matrix_A':[[str(expr(v))for v in row]for row in A],
     'epsilon_forcing':[str(expr(v))for v in forcing],
     'rank_A':len(pivots),
     'augmented_rref':[[str(expr(v))for v in row]for row in aug],
     'consistent':not bool(obstruct),
     'obstruction_left_vectors':[[str(expr(v))for v in transform[i]]for i in obstruct],
     'obstruction_forcing':[str(expr(aug[i][4]))for i in obstruct],
     'scope':'Restricted parity-preserving D2-D6 charge/point continuation only, not a general corrected no-go.'}
if not obstruct:
    sol=[zero]*4
    for i,pivot in enumerate(pivots):sol[pivot]=-aug[i][4]
    out['one_solution']=[str(expr(v))for v in sol]
(ROOT/'beyond_alpha_tuned.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2))
