"""Exact bounded-height exclusion for the Fibonacci JSR parameter.
Dependencies: Python 3, SymPy. No floating point arithmetic is used in certification.
The LLL basis is only a search aid; the verifier checks unimodularity,
row membership, and exact Gram--Schmidt squared lengths.
"""
from fractions import Fraction as Q
from math import isqrt
from time import monotonic
from sympy import Matrix
from sympy.polys.matrices import lll as lll_impl

# Avoid float conversion in some versions of SymPy's LLL rounding routine.
lll_impl.mfloor = lambda x: int(x.numerator // x.denominator)

def approximation(N=17, digits=600):
    F=[0,1]; t=[1,2,2]
    for n in range(2,N+2): F.append(F[-1]+F[-2])
    for n in range(2,N+1): t.append(t[n]*t[n-1]-t[n-2])
    # For n>=4, t[n+1] >= 2*t[n] and >= t[n]*t[n-1]/2.
    # Thus |log(alpha*)-log(alpha_N)| <= 8 F[N+1]/t[N]^2.
    M=10**digits
    assert 16*F[N+1]*M < t[N]**2
    a=t[N]**F[N+1]; b=t[N+1]**F[N]
    if N%2: a,b=b,a
    assert 0<a<b
    p=a*M//b
    # alpha_N < 1 and exp(delta)-1 < 2 delta for delta<1/2.
    # Therefore |alpha* - p/M| < 2/M.
    return M,p

def gs_squared(B):
    star=[]; norms=[]
    for row in B:
        v=list(map(Q,row))
        for s,n in zip(star,norms):
            c=sum(x*y for x,y in zip(row,s))/n
            v=[x-c*y for x,y in zip(v,s)]
        n=sum(x*x for x in v)
        assert n>0
        star.append(v); norms.append(n)
    return norms

def certify(d, M, p):
    k=d+1
    z=[M]+[p**i//M**(i-1) for i in range(1,k)]
    A=Matrix([[int(i==j) for j in range(k)]+[z[i]] for i in range(k)])
    B=A.lll(delta=Q(3,4))
    rows=[[int(x) for x in row] for row in B.tolist()]
    U=Matrix([row[:-1] for row in rows]); assert abs(U.det())==1
    assert U*A==B
    m=min(gs_squared(rows))
    # If P(alpha*)=0 and max |a_i|<=H, the corresponding vector has
    # length^2 <= H^2 * (k+k^4) since |z_i-M*alpha*^i| < 1+2i.
    H=isqrt((m.numerator-1)//(m.denominator*(k+k**4)))
    assert H**2*(k+k**4)<m
    digits=len(str(H))-1
    print(f'degree <= {d}: height 10^{digits} excluded; H_cert={H}',flush=True)
    return H,rows

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--degrees',default='1,2,3,5,10')
    parser.add_argument('--N',type=int,default=17)
    parser.add_argument('--digits',type=int,default=600)
    args=parser.parse_args()
    start=monotonic(); M,p=approximation(args.N,args.digits)
    print('certified |alpha* - p/10^digits| < 2/10^digits; digits=',args.digits, 'approximation_time=',round(monotonic()-start,2),flush=True)
    print('p=',p,flush=True)
    for d in map(int,args.degrees.split(',')): certify(d,M,p)
