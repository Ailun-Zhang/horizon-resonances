import time, sys
import mpmath as mp
import thermal_num as T
name = sys.argv[1]
t0=time.time(); T.init_worker(name, 60); print('init', time.time()-t0)
prev=None
for N in (50, 70, 90):
    t0=time.time(); r = T.solve_k(('1e-3', N)); 
    print(N, 'time', round(time.time()-t0,1), 'cres', r['cres'])
    cur=[mp.mpf(x) for row in r['dphi1'] for x in row]
    if prev: print('  max diff vs prev N', mp.nstr(max(abs(a-b) for a,b in zip(cur,prev)),5))
    prev=cur
print(r['dphi1']); print(r['gh'])
