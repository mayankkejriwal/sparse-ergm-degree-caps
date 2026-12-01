"""Transport the pooled village fits to larger n (memo 10): same natural parameters, n = 211..16000,
with and without the cap, from an ER start and from a hub start. Reports E/n and max degree after burn-in."""
import subprocess, numpy as np, math, json
from multiprocessing import Pool
from fit import lam_of
P={'borrowmoney':(0.964,-0.710,22),'rel':(-0.034,0.117,12)}
jobs=[(lay,n,cap,start) for lay in P for n in (211,1000,4000,16000) for cap in ('cap','nocap') for start in ('er','hub')]
def go(j):
    lay,n,cap,start=j; b,th,D=P[lay]
    B,SW,EV=(200,100,10) if not (n>=16000 and cap=='nocap' and start=='hub') else (30,20,5)
    cmd=['./ergm_fit','-n',str(n),'-lam','%.10g'%lam_of(b,n),'-theta','%.10g'%th,'-m','te','-dcap',str(D if cap=='cap' else 10**7),
         '-stopE','40','-burn',str(B),'-sweeps',str(SW),'-every',str(EV),'-seed','3']
    if start=='hub': cmd.append('-inithub')
    o=subprocess.run(cmd,capture_output=True,text=True).stdout
    if 'STOP' in o: return dict(lay=lay,n=n,cap=cap,start=start,En=float('inf'),dmax=float('nan'),note='E/n exceeded 40')
    S=np.array([[float(x) for x in l.split()[2:8]] for l in o.splitlines() if l.startswith('s ')])
    return dict(lay=lay,n=n,cap=cap,start=start,En=float(S[:,0].mean()/n),TEn=float(S[:,2].mean()/n),dmax=float(S[:,5].mean()))
if __name__=='__main__':
    with Pool(10) as p: res=p.map(go,jobs,chunksize=1)
    json.dump(res,open('transport.json','w'))
    for r in res: print('%-12s n=%6d %-6s start=%-4s  E/n %8.2f  max degree %8.0f'%(r['lay'],r['n'],r['cap'],r['start'],r['En'],r['dmax']))
