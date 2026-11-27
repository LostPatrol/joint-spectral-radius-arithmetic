"""Exact finite-height exclusion for {U, alpha V}, 1/2 <= alpha <= 1.

Requires Python 3 only. Run:
  python sturmian_jsr_exact_search.py --denominator 1000000000000000000
  python sturmian_jsr_exact_search.py --denominator 1000000 --power 2

For --power k, tests alpha**k=a/b, in lowest terms, b<=denominator.
No floating-point arithmetic is used. The mathematical input is the
Morris--Sidorov (2013) Theorem 2.3(ii) plateau endpoint formula.
The output is a finite-height exclusion, not a proof about all rationals.
"""
from fractions import Fraction
import argparse

U=(1,1,0,1); V=(1,0,1,1)

def mm(a,b):
    x,y,z,w=a; u,v,s,t=b
    return x*u+y*s,x*v+y*t,z*u+w*s,z*v+w*t

def tr(a): return a[0]+a[3]

def mul(a,b,D):
    x,y=a; z,w=b
    return x*z+D*y*w,x*w+y*z

def pw(a,n,D):
    r=(1,0)
    while n:
        if n&1: r=mul(r,a,D)
        n//=2
        if n: a=mul(a,a,D)
    return r

def sign(x,y,D):
    """Sign of x+y*sqrt(D), using only integers."""
    if x==0: return (y>0)-(y<0)
    if y==0: return (x>0)-(x<0)
    if x>0 and y>0: return 1
    if x<0 and y<0: return -1
    z=x*x-D*y*y
    return ((z>0)-(z<0))*(1 if x>0 else -1)

def endpoints(A,B,q1,q2):
    """Return M=AB, lower and upper alpha-plateau endpoints.
    An endpoint tuple (x,y,z,w,D) represents
    (x+y*sqrt(D))/(z+w*sqrt(D)), denominator strictly positive.
    """
    M=mm(A,B); T=tr(M); D=T*T-4; q=q1+q2
    a=(tr(A)*D,2*tr(mm(A,M))-T*tr(A))
    b=(tr(B)*D,2*tr(mm(B,M))-T*tr(B))
    x,y=pw(a,q,D); x*=2**q1; y*=2**q1
    z,w=pw((T,1),q1,D); z*=(2*D)**q; w*=(2*D)**q
    lower=(x,y,z,w,D)
    x,y=pw((T,1),q2,D); x*=(2*D)**q; y*=(2*D)**q
    z,w=pw(b,q,D); z*=2**q2; w*=2**q2
    upper=(x,y,z,w,D)
    return M,lower,upper

def raise_ep(ep,k):
    x,y,z,w,D=ep
    a,b=pw((x,y),k,D); c,d=pw((z,w),k,D)
    return a,b,c,d,D

def compare(f,x):
    """Sign of rational f minus endpoint x."""
    if isinstance(x,Fraction): return (f>x)-(f<x)
    a,b,c,d,D=x
    return sign(f.numerator*c-f.denominator*a,
                f.numerator*d-f.denominator*b,D)

def closest_gt(L,N):
    """Smallest rational strictly above L in Farey sequence of order N.
    Preconditions: 0 <= L < 1, N >= 1.
    Maintains adjacent fractions a/b <= L < c/d with bc-ad=1.
    Accelerates repeated mediant steps by integer binary search.
    """
    a,b,c,d=0,1,1,1
    while b+d<=N:
        f=Fraction(a+c,b+d)
        if compare(f,L)<=0:
            lo,hi=1,(N-b)//d
            while lo<hi:
                k=(lo+hi+1)//2
                if compare(Fraction(a+k*c,b+k*d),L)<=0: lo=k
                else: hi=k-1
            a,b=a+lo*c,b+lo*d
        else:
            lo,hi=1,(N-d)//b
            while lo<hi:
                k=(lo+hi+1)//2
                if compare(Fraction(c+k*a,d+k*b),L)>0: lo=k
                else: hi=k-1
            c,d=c+lo*a,d+lo*b
    return Fraction(c,d)

def single(f,k,cap):
    p1,q1,A,p2,q2,B=0,1,U,1,1,V
    while q1+q2<=cap:
        p,q=p1+p2,q1+q2
        M,lo,hi=endpoints(A,B,q1,q2)
        lo,hi=raise_ep(lo,k),raise_ep(hi,k)
        if compare(f,lo)<0:
            p2,q2,B=p,q,mm(B,A)
        elif compare(f,hi)>0:
            p1,q1,A=p,q,M
        else: return p,q,tr(M)
    return None

def search(N,k=1,cap=300):
    if min(N,k,cap)<1: raise ValueError('positive arguments required')
    nodes=empty=maxvisit=0; cert=[]; unresolved=[]
    l0,h0=Fraction(1,2**k),Fraction(1)
    # Endpoints of the requested closed domain are certified separately.
    edge={f:single(f,k,cap) for f in (l0,h0) if f.denominator<=N}
    def go(L,H,p1,q1,A,p2,q2,B):
        nonlocal nodes,empty,maxvisit
        f=closest_gt(L,N)
        if compare(f,H)>=0:
            empty+=1; return
        p,q=p1+p2,q1+q2
        if q>cap:
            unresolved.append((p,q,f)); return
        nodes+=1; maxvisit=max(maxvisit,q)
        M,lo,hi=endpoints(A,B,q1,q2)
        lo,hi=raise_ep(lo,k),raise_ep(hi,k)
        # Plateau endpoints are ordered by frequency; the only clipping
        # necessary is against the original rational domain boundaries.
        if isinstance(L,Fraction) and compare(L,hi)>=0:
            go(L,H,p,q,M,p2,q2,B); return
        if isinstance(H,Fraction) and compare(H,lo)<=0:
            go(L,H,p1,q1,A,p,q,mm(B,A)); return
        lo_inside=not isinstance(L,Fraction) or compare(L,lo)<0
        hi_inside=not isinstance(H,Fraction) or compare(H,hi)>0
        # Optional witness: a rational in the plateau (not needed to prune).
        C=lo if lo_inside else L
        candidate=closest_gt(C,N)
        if compare(candidate,hi)<=0 and compare(candidate,H)<0:
            cert.append((q,p,candidate,tr(M)))
        # Closed plateaus have been certified, so recurse on open gaps only.
        if lo_inside: go(L,lo,p1,q1,A,p,q,mm(B,A))
        if hi_inside: go(hi,H,p,q,M,p2,q2,B)
    go(l0,h0,0,1,U,1,1,V)
    all_certified=not unresolved and all(v is not None for v in edge.values())
    print('denominator bound:',N,'power:',k)
    print('all parameters certified:',all_certified)
    print('visited plateaus:',nodes,'empty gaps:',empty,'max visited period:',maxvisit)
    print('boundary certificates (p,q,trace):',edge)
    print('longest sampled witness (q,p,alpha**k,trace):',max(cert,default=None))
    print('unresolved:',unresolved)
    return all_certified

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--denominator',type=int,default=10**6)
    parser.add_argument('--power',type=int,default=1)
    parser.add_argument('--period-cap',type=int,default=300)
    a=parser.parse_args()
    search(a.denominator,a.power,a.period_cap)
