"""Exact certificate, Python 3.10+ standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb,lcm

def partitions(s):
    if not s:
        yield []
        return
    v=s&-s
    for p in partitions(s^v):
        yield [v]+p
        for i in range(len(p)):
            yield p[:i]+[p[i]|v]+p[i+1:]

def solve(n):
    nodes=[h for i in range(n) for h in product((0,1),repeat=i)]
    idx={h:i for i,h in enumerate(nodes)}
    paths=list(product((0,1),repeat=n))
    W=lcm(*[(n+1)*comb(n,sum(x)) for x in paths])
    L=lcm(*range(1,W*n+1))
    masks=[(sum(1<<idx[x[:i]] for i in range(n)),
            sum(1<<idx[x[:i]] for i in range(n) if x[i]),
            W//((n+1)*comb(n,sum(x)))) for x in paths]
    d=len(nodes)
    size=1<<d
    cost=[0]*size
    for S in range(1,size):
        a=b=z=0
        for m,y,w in masks:
            t=(S&m).bit_count()
            k=(S&y).bit_count()
            if t:
                a+=w*t;b+=w*k;z+=w*k*k*(L//t)
        assert a>0 and L%a==0
        cost[S]=z-b*b*(L//a)
        assert cost[S]>=0
    dp=[0]*size
    count=[0]*size; count[0]=1
    checks=0
    for S in range(1,size):
        least=S&-S
        rem=S^least
        best=cost[S]; ways=1;checks+=1
        T=rem
        while T:
            B=(rem^T)|least
            value=cost[B]+dp[T]
            if value<best:
                best=value;ways=count[T]
            elif value==best:
                ways+=count[T]
            checks+=1
            T=(T-1)&rem
        dp[S]=best;count[S]=ways
    assert checks==(3**d-1)//2
    assert dp[-1]==cost[-1] and count[-1]==1
    if n<=3:
        # Different recursive enumeration; direct Fraction costs for each block.
        def direct(B):
            a=b=z=F(0)
            hs={nodes[i] for i in range(d) if B>>i&1}
            for x in paths:
                wt=F(1,(n+1)*comb(n,sum(x)))
                yy=[x[i] for i in range(n) if x[:i] in hs]
                if yy:
                    a+=wt*len(yy);b+=wt*sum(yy)
                    z+=wt*F(sum(yy)**2,len(yy))
            return z-b*b/a
        independent={B:direct(B) for B in range(1,size)}
        vals=[sum(independent[B] for B in p) for p in partitions(size-1)]
        assert min(vals)==F(dp[-1],W*L) and vals.count(min(vals))==1
    value=F(dp[-1],W*L*n)
    assert value==F(n+2,12*n)
    print(n,d,checks,value,count[-1],sep=" | ")

if __name__=="__main__":
    print("N | nodes | DP candidates | minimum scalar REL | optimum partitions")
    for n in range(1,5):solve(n)
    for n in range(5,101):assert F(9*n*n-47*n+20,200*n*n)>0
    print("PASS: exact unique optimum for N=1..4; analytic failure threshold N=5.")
