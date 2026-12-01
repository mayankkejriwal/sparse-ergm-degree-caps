"""Q1: check the Stirling reduction of F(M)=(M-1)!! rho^{M/2} and G(T)=T!/((T/3)! 6^{T/3}) q^T
to n*[ (mb/2) log(e^b mb/e) + (tb/3) log(a^3 tb^2/(2e^2)) ] + const, and the multinomial term."""
import math, numpy as np
from math import lgamma, log
def logF(M,b,n):  # (M-1)!! = M!/((M/2)! 2^{M/2})
    rho=math.exp(b)/n
    return lgamma(M+1)-lgamma(M/2+1)-(M/2)*log(2)+(M/2)*log(rho)
def logG(T,a,n):
    q=a*n**(-2/3)
    return lgamma(T+1)-lgamma(T/3+1)-(T/3)*log(6)+T*log(q)
b,th=0.3,0.4; a=math.exp(b+th)
print("residual = exact - n*formula; should tend to 0.5 log2 + 0.5 log3 =",0.5*log(2)+0.5*log(3))
for n in (10**3,10**4,10**5,10**6,10**7,10**8):
    for mb,tb in ((0.8,0.3),(1.7,0.9)):
        M=2*round(mb*n/2); T=3*round(tb*n/3); mbe=M/n; tbe=T/n
        form=n*((mbe/2)*log(math.exp(b)*mbe/math.e)+(tbe/3)*log(a**3*tbe**2/(2*math.e**2)))
        print(n,mb,tb,"%.3e"%(logF(M,b,n)+logG(T,a,n)-form))
# multinomial
x=np.array([0.1,0.2,0.3,0.4]); d=len(x)
for n in (10**3,10**5,10**7):
    N=np.round(x*n); N[-1]=n-N[:-1].sum(); xe=N/n
    ex=lgamma(n+1)-sum(lgamma(v+1) for v in N)
    form=n*(-(xe*np.log(xe)).sum())-0.5*np.log(xe).sum()-(d-1)/2*log(2*math.pi*n)
    print("multinomial n=%d residual %.2e"%(n,ex-form))
