# The 16 common points of the four quadrics Q_a = Q_b on {y in C^6, sum y = 0}; Q_a = sum of y_i y_j over the 1-factor F_a of K_6
S=[]
for x in range(5): S.append([(5,x),((x+1)%5,(x-1)%5),((x+2)%5,(x-2)%5)])
assert len({frozenset(e) for s in S for e in s})==15
def B(s,y,u): return sum(y[i]*u[j]+y[j]*u[i] for i,j in s)
def rank(M,p):
    M=[[a%p for a in r] for r in M];r=0
    for c in range(len(M[0])):
        k=next((i for i in range(r,len(M)) if M[i][c]),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r];iv=pow(M[r][c],-1,p);M[r]=[a*iv%p for a in M[r]]
        for i in range(len(M)):
            if i!=r: f=M[i][c];M[i]=[(a-f*b)%p for a,b in zip(M[i],M[r])]
        r+=1
        if r==len(M): break
    return r
def jac(y,p):
    E=[[(i==j)-(i==5) for i in range(6)] for j in range(5)]
    return rank([[B(S[x],y,e)-B(S[0],y,e) for e in E] for x in range(1,5)],p)
sol=[]
for i in range(6):
    y=[-1]*6;y[i]=5; assert len({B(s,y,y) for s in S})==1; sol.append((y,jac(y,1000003)))
print('real: 6 solutions, Jacobian ranks',[r for _,r in sol],'gram',{sum(a*b for a,b in zip(u,v)) for u,_ in sol for v,_ in sol})
c=0
for P in (1000003,):
    for W in [t for t in (pow(g,(P-1)//3,P) for g in (2,3,5,7)) if t!=1][:1]:
        for s in S:
            for z in (W,W*W%P):
                y=[0]*6
                for k,(i,j) in enumerate(s): y[i]=y[j]=pow(z,k,P)
                assert sum(y)%P==0 and all(B(t,y,y)%P==0 for t in S); print('isotropic: rank',jac(y,P)); c+=1
print('isotropic solutions',c,'total',c+6)
