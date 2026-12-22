# Exact check over Q(sqrt5): the six solutions (up to sign) for type (0,0,1,2) and the sums of inner products
from fractions import Fraction as F
import itertools
class Z:
    __slots__=('a','b')
    def __init__(s,a,b=0): s.a=F(a);s.b=F(b)
    def __add__(s,o): o=w(o);return Z(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Z(-s.a,-s.b)
    def __sub__(s,o): return s+(-w(o))
    def __rsub__(s,o): return w(o)-s
    def __mul__(s,o): o=w(o);return Z(s.a*o.a+5*s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s): n=s.a**2-5*s.b**2;return Z(s.a/n,-s.b/n)
    def __eq__(s,o): o=w(o);return s.a==o.a and s.b==o.b
    def __repr__(s): return f'({s.a}+{s.b}r5)'
def w(x): return x if isinstance(x,Z) else Z(x)
def mul(a,b):
    a0,a1,a2,a3=a;b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0)
cj=lambda a:(a[0],-a[1],-a[2],-a[3])
dot=lambda x,y:sum((p*q for p,q in zip(x,y)),Z(0))
q4=Z(F(1,4));E=[tuple(Z(int(i==k)) for i in range(4)) for k in range(4)]
def even(p): return sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))%2==0
def run(o):
    s=Z(0,F(o,4))
    p=[E[0]]+[(-q4,)+tuple(s*t for t in S) for S in((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
    sols=[]
    five=[c for c in itertools.permutations(range(5)) if even(c) and all(c[i]!=i for i in range(5)) and c[c[c[c[c[0]]]]]==0 and len({0,c[0],c[c[0]],c[c[c[0]]]})==4]
    for c in five:
        # rotation M: p_a -> p_c(a);  M = 4/5 sum p_c(a) p_a^T ; left factor: L_I -> M L_I M^T, value = image of 1
        app=lambda x:tuple(sum((Z(F(4,5))*p[c[a]][r]*dot(p[a],x) for a in range(5)),Z(0)) for r in range(4))
        ap_t=lambda x:tuple(sum((Z(F(4,5))*p[a][r]*dot(p[c[a]],x) for a in range(5)),Z(0)) for r in range(4))
        rho=lambda I:app(mul(I,ap_t(E[0])))
        for t in (1,2,3):
            I=[None]*5;I[0]=E[t];x=0
            for _ in range(4): I[c[x]]=rho(I[x]);x=c[x]
            if rho(I[x])!=E[t]: continue
            J=[mul(mul(cj(p[a]),I[a]),p[a]) for a in range(5)];K=[mul(I[a],p[a]) for a in range(5)]
            G=lambda a,b:dot(I[a],I[b])+dot(J[a],J[b])+2*dot(K[a],K[b])
            if all(G(a,b)==(4 if a==b else -1) for a in range(5) for b in range(5)):
                if not any(all(I[a]==T[a] for a in range(5)) or all(I[a]==tuple(-y for y in T[a]) for a in range(5)) for T in sols): sols.append(I)
    print('orient',o,'5-cycles',len(five),'solutions up to sign',len(sols))
    for S in sols: print('  sum_a <I_a,I_a\'>:',[sum((dot(S[a],T[a]) for a in range(5)),Z(0)) for T in sols])
run(1);run(-1)
