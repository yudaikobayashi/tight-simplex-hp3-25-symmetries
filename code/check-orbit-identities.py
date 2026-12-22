# random float test of the identities inside the orbit lemma
import numpy as np
rng=np.random.default_rng(3)
def m(a,b):
    a0,a1,a2,a3=a;b0,b1,b2,b3=b
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0])
c=lambda a:a*np.array([1,-1,-1,-1.]);I=np.array([0,1.,0,0]);one=np.array([1.,0,0,0]);e=0
def M(*a):
    r=a[0]
    for b in a[1:]:r=m(r,b)
    return r
for _ in range(200):
    p,r,s,P,R_,S_=[v/np.linalg.norm(v) for v in rng.normal(size=(6,4))]
    A=one+m(c(p),P);R=m(c(r),R_);R1=M(c(r),I,R_);S=m(c(s),S_);S1=M(c(s),I,S_)
    Ep,Em,Gp,Gm=(R-1j*R1)/2,(R+1j*R1)/2,(S-1j*S1)/2,(S+1j*S1)/2
    F=[]
    for j in range(5):
        t=2*np.pi*j/5;z=lambda k:np.array([np.cos(k*t),np.sin(k*t),0,0])
        F.append(np.sum((A+M(c(r),z(1),R_)+M(c(s),z(2),S_))**2))
    f=np.fft.fft(F)/5
    n,N=M(c(r),I,r),M(c(R_),I,R_);u=m(r,c(s));v=m(R_,c(S_));q=M(c(s),I,s)
    gram=n@N+M(p,n,c(p))@M(P,N,c(P))+2*m(p,n)@m(P,N)
    e=max(e,abs(f[0]-(A@A+2)),abs(f[1]-2*(A@Ep+Em@Gp)),abs(f[2]-2*(A@Gp+Em@Gm)),
      abs(abs(Em@Gp)-.5*np.hypot(*u[:2])*np.hypot(*v[:2])),abs(abs(Em@Gm)-.5*np.hypot(*u[2:])*np.hypot(*v[2:])),
      abs(u[0]**2+u[1]**2-(1+n@q)/2),abs(4*abs(A@Ep)**2-(A@A+gram)/2))
print('max error in the orbit lemma identities',e)
