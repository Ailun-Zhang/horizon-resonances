"""Tolerance / radial endpoint verification of the four-scalar exterior."""
from aligned_full4 import *
out=[]
s0,o0,*_=run();out.append(o0)
s1,o1,*_=run(left=-16.,end=1000.,tol=1e-11,initial=None);out.append(o1)
pts=np.array([-8.,0.,10.,50.,100.,200.,400.])
comparison={'sample_s':pts.tolist(),'max_abs_all_fields_velocity_B_beta_difference':float(np.max(abs(s1.sol(pts)-s0.sol(pts)))),'sample_differences':(s1.sol(pts)-s0.sol(pts)).tolist(),'runs':out}
(ROOT/'full4_validation.json').write_text(json.dumps(comparison,indent=2),encoding='utf8')
print(json.dumps(comparison,indent=2),flush=True)
ss=np.r_[np.linspace(-16,20,1400),np.linspace(20.25,1000,3920)]
zz=s1.sol(ss);speed=geom(zz[:4],zz[5:9])[2];V=M.vg(*zz[:4],*CH)[0]
con=(1+zz[9])**2+speed-V/(6*np.exp(2*zz[4]))
np.savetxt(ROOT/'aligned_full4_profile_fine.csv',np.column_stack([ss,zz.T,speed,con,np.log(speed)+2*ss-np.log(6)]),delimiter=',',header='s,x1,x2,y1,y2,B,x1_s,x2_s,y1_s,y2_s,beta,r2_minus_tidal,constraint,log_minus_tidal',comments='')
dense_s=np.r_[np.linspace(-14.,20.,10001),np.linspace(20.,400.,10001)]
dense_delta=abs(s1.sol(dense_s)-s0.sol(dense_s))
state_index,point_index=np.unravel_index(np.argmax(dense_delta),dense_delta.shape)
dense_result={'domain':[-14,400],'grid_points':len(dense_s),
              'max_abs_state_difference':float(dense_delta[state_index,point_index]),
              'max_at_s':float(dense_s[point_index]),'state_index':int(state_index),
              'note':'Dense common-radius comparison of independently converged BVP splines; not an interval-arithmetic certificate.'}
(ROOT/'full4_dense_validation.json').write_text(json.dumps(dense_result,indent=2),encoding='utf8')
print('DENSE_VALIDATION',json.dumps(dense_result),flush=True)
