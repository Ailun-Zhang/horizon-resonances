"""Continue the symmetric Z=0 branches into nonsymmetric cubic geometries."""
from survey_core import *

def main():
    out=[]
    cases=[('binary_Z0_deform',tensor(2,{(0,1,1):2}),MODELS['binary_st2plus'],[1.0185185185185186,1.0555555555555556,.5555555555555556,-.8125,-.4791666666666667,1.6666666666666667],[-29/51,-16/15,16/17,4/5]),
      ('ternary_Z0_deform',tensor(3,{(0,1,2):1}),MODELS['ternary_stuplus'],[95/36,35/12,59/96,35/36,-35/32,-25/96,23/12,71/32],[-29/51,-16/15,-37/25,16/17,4/5,16/25]),
      ('ternary_Z0_deform2',tensor(3,{(0,1,2):1}),MODELS['ternary_stuplus2'],[95/36,35/12,59/96,35/36,-35/32,-25/96,23/12,71/32],[-29/51,-16/15,-37/25,16/17,4/5,16/25])]
    # st2 charges above are d122=1; use a matched deformation from that seed.
    cases[0]=(cases[0][0],tensor(2,{(0,1,1):1}),tensor(2,{(0,1,1):1,(0,0,0):-.3}),cases[0][3],cases[0][4])
    for name,ds,dt,ch,start in cases:
        pt=np.array(start)
        for u in np.linspace(0,1,21):
            m=Cubic(name,(1-u)*ds+u*dt);sol=m.newton(pt,ch,tol=2e-12)
            if sol is None:print('FAIL',name,u,flush=True);break
            pt=sol
            if u in [0,.25,.5,.75,1]:
                r=m.analyze(pt,ch);r['deformation']=float(u);r['d']=m.d.tolist();out.append(r);print(json.dumps(r),flush=True)
    with open('survey_other.json','w') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
