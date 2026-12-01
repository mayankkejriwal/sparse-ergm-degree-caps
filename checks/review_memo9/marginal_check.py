"""Q4: (i) -Hess Phi in x-coords equals diag(1/x) - k k^T/(2mb) - (2/(3tb)) t t^T (finite differences of Phi);
(ii) Gaussian on tangent space with precision H has (dm,dt)-marginal covariance (C^-1 - W^-1)^-1;
(iii) S (C^-1-W^-1)^-1 S^T equals the finite-difference Hessian of chi (independent of predict.grad_hess:
     we recompute chi by direct maximisation of Phi over x);
(iv) Phi is not concave in x globally (memo says 'the concave function N -> n Phi(N/n) + g0.N')."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import sys, math, numpy as np
sys.path.insert(0,_ROOT + '/checks/clt')
from predict import stat_point
from scipy.optimize import minimize
def types(D): return [(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
def Phi(x,b,th,K,T,lf):
    a=math.exp(b+th); mb=x@K; tb=x@T
    H=-(x[x>0]*np.log(x[x>0])).sum()
    g=(mb/2)*math.log(math.exp(b)*mb/math.e) if mb>0 else 0
    h=(tb/3)*math.log(a**3*tb**2/(2*math.e**2)) if tb>0 else 0
    return H-x@lf+g+h
def xstar(b,th,D):
    _,z=stat_point(b,th,D); u,v=z; S=types(D)
    K=np.array([k for k,t in S],float); T=np.array([t for k,t in S],float)
    lf=np.array([math.lgamma(k+1)+math.lgamma(t+1) for k,t in S])
    lw=K*u+T*v-lf; w=np.exp(lw-lw.max()); return w/w.sum(),K,T,lf
worst=[0,0,0]
for D in (2,3,4,5,6,8):
  for b,th in ((0,-1),(0,0),(0,0.5),(0.5,1.5),(-1,2)):
    x,K,T,lf=xstar(b,th,D); d=len(x)
    mb,tb=x@K,x@T
    # tangent basis: e_j - e_0
    B=np.zeros((d,d-1)); 
    for j in range(1,d): B[j,j-1]=1; B[0,j-1]=-1
    Hx=np.diag(1/x)-np.outer(K,K)/(2*mb)-(2/(3*tb))*np.outer(T,T)
    Ht=B.T@Hx@B
    # (i) finite-difference Hessian of -Phi on tangent basis
    h=1e-2*x.min(); f=lambda y: -Phi(x+B@y,b,th,K,T,lf)
    Hfd=np.zeros((d-1,d-1)); I_=np.eye(d-1)
    for i in range(d-1):
      for j in range(d-1):
        Hfd[i,j]=(f(h*I_[i]+h*I_[j])-f(h*I_[i]-h*I_[j])-f(-h*I_[i]+h*I_[j])+f(-h*I_[i]-h*I_[j]))/(4*h*h)
    e1=np.max(np.abs(Hfd-Ht))/np.max(np.abs(Ht))
    # stationarity: gradient of Phi on tangent space ~ 0
    gr=np.array([(Phi(x+h*B[:,i],b,th,K,T,lf)-Phi(x-h*B[:,i],b,th,K,T,lf))/(2*h) for i in range(d-1)])
    # (ii) marginal covariance
    Cov_t=np.linalg.inv(Ht)            # covariance of tangent coords y; dx = B y
    A=np.vstack([K,T])                 # z = A dx
    Cz=A@B@Cov_t@B.T@A.T
    C=np.array([[x@(K-mb)**2,x@((K-mb)*(T-tb))],[x@((K-mb)*(T-tb)),x@(T-tb)**2]])
    W=np.diag([2*mb,1.5*tb])
    target=np.linalg.inv(np.linalg.inv(C)-np.linalg.inv(W))
    e2=np.max(np.abs(Cz-target))/np.max(np.abs(target))
    # also: under first term only (multinomial precision), z covariance should be C
    Ht0=B.T@np.diag(1/x)@B; Cz0=A@B@np.linalg.inv(Ht0)@B.T@A.T
    e0=np.max(np.abs(Cz0-C))
    worst=[max(worst[0],e1),max(worst[1],e2),max(worst[2],e0)]
    print("D=%d b=%.1f th=%.1f |gradPhi|=%.1e  rel err Hess-formula %.1e  marginal vs (C^-1-W^-1)^-1 %.1e  first-term marginal vs C %.1e  min eig Ht %.3f"%(D,b,th,np.abs(gr).max(),e1,e2,e0,np.linalg.eigvalsh(Ht).min()))
print("worst",worst)
# (iii) S(C^-1-W^-1)^-1 S^T vs Hessian of chi computed by direct numerical max of Phi (independent route)
def chi(b,th,D):
    x0,K,T,lf=xstar(b,th,D); d=len(x0)
    def negphi(y):
        w=np.exp(y-y.max()); x=w/w.sum(); return -Phi(x,b,th,K,T,lf)
    r=minimize(negphi,np.log(x0),method='BFGS',options={'gtol':1e-12})
    return -r.fun
S=np.array([[0.5,1],[0,1]])
for D in (2,4,6):
  for b,th in ((0,0),(0.3,0.8)):
    x,K,T,lf=xstar(b,th,D); mb,tb=x@K,x@T
    C=np.array([[x@(K-mb)**2,x@((K-mb)*(T-tb))],[x@((K-mb)*(T-tb)),x@(T-tb)**2]]); W=np.diag([2*mb,1.5*tb])
    I=S@np.linalg.inv(np.linalg.inv(C)-np.linalg.inv(W))@S.T
    h=2e-3; Hc=np.zeros((2,2)); e=np.eye(2)
    for i in range(2):
      for j in range(2):
        P=np.array([b,th])
        Hc[i,j]=(chi(*(P+h*e[i]+h*e[j]),D)-chi(*(P+h*e[i]-h*e[j]),D)-chi(*(P-h*e[i]+h*e[j]),D)+chi(*(P-h*e[i]-h*e[j]),D))/(4*h*h)
    print("D=%d b=%.1f th=%.1f formula %s  FD of chi (direct max) %s"%(D,b,th,np.round(I.ravel(),4),np.round(Hc.ravel(),4)))
# (iv) Phi not concave in x: two-point mixture of (0,0) and (D,0) gives Var k = D^2/4 > 2 mb = D for D>4
for D in (6,8):
    S_=types(D); K=np.array([k for k,t in S_],float); T=np.array([t for k,t in S_],float); d=len(S_)
    x=np.full(d,1e-3); x[S_.index((0,0))]+=0.5; x[S_.index((D,0))]+=0.5; x/=x.sum()
    mb,tb=x@K,x@T
    Hx=np.diag(1/x)-np.outer(K,K)/(2*mb)-(2/(3*tb))*np.outer(T,T)
    B=np.zeros((d,d-1))
    for j in range(1,d): B[j,j-1]=1; B[0,j-1]=-1
    print("D=%d near-two-point x: min eig of -Hess Phi on tangent space = %.3f (negative => Phi not concave there)"%(D,np.linalg.eigvalsh(B.T@Hx@B).min()))
