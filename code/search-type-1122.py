# Numerical search (not a proof): 25-point simplices with a symmetry of order 5 of type (1,1,2,2), by Levenberg-Marquardt
# usage: python search-type-1122.py FIRST_SEED END_SEED
import numpy as np,sys
def left(q): # x-> matrix of conj(q)*y
    a,b,c,d=np.moveaxis(q,-1,0)
    return np.stack([np.stack([a,b,c,d],-1),np.stack([-b,a,d,-c],-1),np.stack([-c,-d,a,b],-1),np.stack([-d,c,-b,a],-1)],-2)
def rot(g,p,j):
    t=2*np.pi*np.array(g)*j/p;R=np.zeros((4,4,4))
    for k in range(4):
        c,s=np.cos(t[k]),np.sin(t[k]);R[k]=[[c,-s,0,0],[s,c,0,0],[0,0,c,-s],[0,0,s,c]]
    return R
def solve(g,m,seed,it=300):
    rng=np.random.default_rng(seed);x=rng.normal(size=(m,4,4));x/=np.linalg.norm(x,axis=2,keepdims=True)
    Rs=[rot(g,5,j) for j in range(5)]
    prs=[(a,b,j) for a in range(m) for b in range(a+1) for j in range(5) if not(a==b and j not in(1,2))]
    A=np.array([t[0] for t in prs]);B=np.array([t[1] for t in prs]);RR=np.array([Rs[t[2]] for t in prs])
    def f(x,jac=True):
        y=np.einsum('nkrs,nks->nkr',RR,x[B]);L=left(x[A])
        h=np.einsum('nkrs,nks->nr',L,y)/4
        r=(h**2).sum(1)-7/32
        c=(x**2).sum(2)-1
        if not jac:return np.r_[r,c.ravel()/8]
        J=np.zeros((len(prs)+4*m,m,4,4));n=np.arange(len(prs))
        LR=np.einsum('nkrs,nkst->nkrt',L,RR)
        np.add.at(J,(n,B),np.einsum('nr,nkrt->nkt',h,LR)/2)
        # |conj(x)y| : d wrt x : h = sum conj(x_k) y_k ; use |h|^2 grad = 2 * y_k conj(h)
        def qm(p,q):
            a,b,c_,d=np.moveaxis(p,-1,0);e,f_,g_,k=np.moveaxis(q,-1,0)
            return np.stack([a*e-b*f_-c_*g_-d*k,a*f_+b*e+c_*k-d*g_,a*g_-b*k+c_*e+d*f_,a*k+b*g_-c_*f_+d*e],-1)
        hc=h*np.array([1,-1,-1,-1]);np.add.at(J,(n,A),qm(y,np.repeat(hc[:,None],4,1))/2)
        i=len(prs)
        for a in range(m):
            for k in range(4): J[i,a,k]=x[a,k]/4;i+=1
        return np.r_[r,c.ravel()/8],J.reshape(len(J),-1)
    lam=1e-2;r,J=f(x);c=r@r
    for _ in range(it):
        H=J.T@J;gr=J.T@r
        d=np.linalg.solve(H+lam*np.eye(len(H))*.1,-gr).reshape(x.shape);r2=f(x+d,False)
        if r2@r2<c:
            done=c-r2@r2<1e-13*c;x=x+d;lam=max(lam/4,1e-13);r,J=f(x);c=r@r
            if c<1e-26 or done:break
        else:
            lam*=5
            if lam>1e8:break
    s=np.linalg.svd(J,compute_uv=False)
    return np.sqrt(c/len(r)),int((s>1e-7).sum()),x
if __name__=='__main__':
    a,b=int(sys.argv[1]),int(sys.argv[2])
    for s in range(a,b):
        print('seed',s,'rms residual %.3e'%solve((1,1,2,2),5,s,400)[0],flush=True)
