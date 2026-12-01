"""Side check: diamond prediction evaluated at the shifted type law (centre of Lemma 14.5) rather than x*."""
import math, numpy as np
exec(open('type_shift.py').read().split('Smat=')[0])
obs={(4000,0):14.3,(4000,0.5):51.3,(16000,0):35.3,(16000,0.5):125.6}
for (n,th),o in obs.items():
    b=math.log(1/(1-1/n)); g,z=stat_point(b,th,D); u,v=z
    lw=K*u+T*v-lf; xs=np.exp(lw-lw.max()); xs/=xs.sum(); eps=n**(-1/3)
    x0=argmax(lambda x: Phi(x,b,th), xs)
    # linear shift x_n - x* = eps * H^{-1} grad l on tangent space
    d=len(xs); B=np.zeros((d,d-1))
    for j in range(1,d): B[j,j-1]=1; B[0,j-1]=-1
    mb,tb=x0@K,x0@T
    Hx=np.diag(1/x0)-np.outer(K,K)/(2*mb)-(2/(3*tb))*np.outer(T,T)
    h=1e-6; gl=np.array([(ell(x0+h*B[:,i],b,th)-ell(x0-h*B[:,i],b,th))/(2*h) for i in range(d-1)])
    xl=x0+eps*B@np.linalg.solve(B.T@Hx@B,gl)
    print("n=%5d th=%.1f  diamonds at x*: %.1f   at linearly shifted centre: %.1f   observed %.1f"%(n,th,n**(2/3)*ell(x0,b,th),n**(2/3)*ell(xl,b,th),o))
