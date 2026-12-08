import math,numpy as np
from fractions import Fraction
from decimal import Decimal,localcontext
from functools import lru_cache
from scipy.stats import binom
def halfup(x):
 a=np.floor(x);return a+((x-a)>=0.5)
@lru_cache(maxsize=100000)
def bpm(n,p):
 if n==1:return np.array([1-p,p])
 if n<32:return np.array([math.comb(n,j)*p**j*(1-p)**(n-j) for j in range(n+1)])
 return binom.pmf(np.arange(n+1),n,p)
def trunc(nps,k):
 a=np.array([1.])
 for n,p in nps:a=np.convolve(a,bpm(n,p)[:k+1])[:k+1]
 return a
def cdf_precise(nps,k,decimal_precision=None):
 def run(cast):
  one=cast(1);zero=cast(0);a=[one]
  for n,p0 in nps:
   p=Fraction.from_float(float(p0)) if cast is Fraction else Decimal.from_float(float(p0))
   q=one-p;terms=[cast(math.comb(n,j))*(p**j)*(q**(n-j)) for j in range(min(n,k)+1)]
   nxt=[zero]*min(k+1,len(a)+len(terms)-1)
   for i,v in enumerate(a):
    for j in range(min(len(terms),len(nxt)-i)):nxt[i+j]+=v*terms[j]
   a=nxt
  return sum(a,zero)
 if decimal_precision is None:return run(Fraction)
 with localcontext() as ctx:ctx.prec=decimal_precision;return run(Decimal)
def solve(counts,probs,centroid):
 nps=[];d=0
 for n,p in zip(counts,probs):
  n=int(n);p=float(p)
  if n<=0 or p<=0:continue
  if p>=1:d+=n
  else:nps.append((n,p))
 meanz=math.fsum(n*p for n,p in nps);mean=d+meanz;va=math.fsum(n*p*(1-p) for n,p in nps);n=sum(v for v,_ in nps)
 if n==0:
  p=np.array([centroid,mean,mean,mean,0.],float);return mean,mean,1.,False,False,False,mean,abs(p-mean),va+(p-mean)**2
 # A near-integer mean is classified from the exact binary-valued probabilities, independent of float summation rounding.
 near=abs(meanz-round(meanz))<=5e-14*max(1,abs(meanz))
 if near:
  fm=sum((Fraction.from_float(p)*n0 for n0,p in nps),Fraction(0));k=fm.numerator//fm.denominator;integer=fm.denominator==1;rounded=int(k+(fm-k>=Fraction(1,2)))+d
 else:k=math.floor(meanz);integer=False;rounded=int(halfup(meanz))+d
 high=min(n,max(k+1,int(centroid)-d,rounded-d));pm=trunc(nps,max(0,high));F=np.cumsum(pm);G=np.cumsum(pm*np.arange(len(pm)));cdf=float(F[min(k,len(F)-1)]);tie=False;unc=False;hp=False
 if abs(cdf-.5)<=1e-10:
  hp=True
  if n<=160:
   v=cdf_precise(nps,k);tie=v==Fraction(1,2);lower=v>=Fraction(1,2);cdf=float(v)
  else:
   v1=cdf_precise(nps,k,80);v2=cdf_precise(nps,k,140);u=Decimal('0.5');lower=v2>=u;unc=((v1>=u)!=(v2>=u) or abs(v2-u)<Decimal('1e-100'))
   if unc and n<=400:
    v=cdf_precise(nps,k);tie=v==Fraction(1,2);lower=v>=Fraction(1,2);unc=False
   cdf=float(v2)
 else:lower=cdf>=.5
 med=d+k+(0 if integer or lower else 1);pr=np.array([centroid,mean,rounded,med,0.],float)
 null=[]
 for v in pr:
  h=v-d
  if h<=0:val=meanz-h
  elif h>=n:val=h-meanz
  else:
   t=min(math.floor(h),len(F)-1);val=meanz-h+2*(h*F[t]-G[t])
  null.append(max(0,val))
 return mean,med,cdf,tie,hp,unc,rounded,np.array(null),va+(pr-mean)**2


