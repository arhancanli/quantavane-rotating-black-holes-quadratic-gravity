"""polar.py: is there a static, t-even, polar perturbation of degree l=2,4,6,8 of a static black hole of quadratic gravity? FLOATING POINT, a numerical
indication and not a proof. Units m=1, metric g=r^2[-X(1+H0 Y)dt^2+(1+H2 Y)dz^2/X+(1+K Y)dOmega^2], Y the Legendre polynomial of degree l.
Equations: E_ab = Box R_ab+2R_acbd R^cd-g_ab|Ric|^2/2-R_ab = 0 and R=0, linearised exactly (Taylor polynomials of degree 4 in z and theta, dual numbers).
(H0,H2,K)=u^b*(polynomials of degree < nb in u=r_h/r), collocation at N points, H0=H2 at the horizon.
The printed number is the smallest singular value: the minimum of ||r^2 E/u^b|| / ||(H0,H2,K)/u^b|| over these functions, in the discrete norm of the points.
A static perturbation that these functions can describe gives a number close to 0. Controls:
 (1) l=0 on Schwarzschild: a static perturbation exists only at m r_h=p_*=0.87616 and must be found there, and not at 0.80 and 0.95;
 (2) l=2 on Schwarzschild with growth r^2 allowed (b=-2): the tidal field of general relativity must be found;
 (3) the same with one changed coefficient in the equations: it must not be found.
What the number does not say: it is NOT a lower bound for the operator. Functions that oscillate fast in ln r far from the hole give the quotient 1/2 for every
l>=1 and every hole, so with more and more polynomials the number must sink to 1/2 or below. The table shows the beginning of this for l=2.
usage: python3 polar.py ./rotation      (./rotation is compiled from rotation.c and supplies the background)"""
import numpy as np,sys,subprocess,math
D=4; mon=[(i,j) for i in range(D+1) for j in range(D+1-i)]; ix={m:n for n,m in enumerate(mon)}
pairs=[(ix[a],ix[b],ix[(a[0]+b[0],a[1]+b[1])]) for a in mon for b in mon if sum(a)+sum(b)<=D]
def mul(a,b):
    c=np.zeros(np.broadcast_shapes(a.shape,b.shape))
    for p,q,r in pairs: c[0,r]+=a[0,p]*b[0,q]; c[1,r]+=a[0,p]*b[1,q]+a[1,p]*b[0,q]
    return c
def d(a,v):
    if v in(0,3): return None
    c=np.zeros_like(a)
    for (i,j),n in ix.items():
        t=(i+1,j) if v==1 else (i,j+1)
        if t in ix: c[:,n]=a[:,ix[t]]*(t[0] if v==1 else t[1])
    return c
def inv(a):
    x=np.zeros_like(a); x[0,0]=1/a[0,0]; two=np.zeros_like(a); two[0,0]=2
    for _ in range(4): x=mul(x,two-mul(a,x))
    return x
def add(T,k,x):
    if x is None: return
    T[k]=T[k]+x if k in T else x.copy()
def tensors(g):                       # g: list of 4 diagonal jets
    gi=[inv(x) for x in g]; G={}
    for a in range(4):
        for b in range(4):
            x=d(g[a],b)
            if x is not None:
                y=.5*mul(gi[a],x); G[a,a,b]=y; G[a,b,a]=y
        for b in range(4):
            x=d(g[b],a)
            if b!=a and x is not None: G[a,b,b]=-.5*mul(gi[a],x)
    def m(p,q): return mul(p,q)
    Rm={}
    R4=range(4)
    for a in R4:
        for b in R4:
            for c in R4:
                for e in R4:
                    if c==e: continue
                    if (a,e,b) in G: add(Rm,(a,b,c,e),d(G[a,e,b],c))
                    if (a,c,b) in G:
                        x=d(G[a,c,b],e); add(Rm,(a,b,c,e),None if x is None else -x)
                    for f in R4:
                        if (a,c,f) in G and (f,e,b) in G: add(Rm,(a,b,c,e),m(G[a,c,f],G[f,e,b]))
                        if (a,e,f) in G and (f,c,b) in G: add(Rm,(a,b,c,e),-m(G[a,e,f],G[f,c,b]))
    Ri={}
    for (a,b,c,e),x in Rm.items():
        if a==c: add(Ri,(b,e),x)
    Ri={k:v for k,v in Ri.items() if k in((0,0),(1,1),(2,2),(3,3),(1,2),(2,1))}
    T={}
    for a,b in [(0,0),(1,1),(2,2),(3,3),(1,2),(2,1),(0,1),(1,0),(0,2),(2,0),(1,3),(3,1),(2,3),(3,2),(0,3),(3,0)]:
        for c in R4:
            if (a,b) in Ri: add(T,(c,a,b),d(Ri[a,b],c))
            for f in R4:
                if (f,c,a) in G and (f,b) in Ri: add(T,(c,a,b),-m(G[f,c,a],Ri[f,b]))
                if (f,c,b) in G and (a,f) in Ri: add(T,(c,a,b),-m(G[f,c,b],Ri[a,f]))
    Rs=sum(m(gi[a],Ri[a,a]) for a in R4)
    up={(a,b):m(m(gi[a],gi[b]),x) for (a,b),x in Ri.items()}
    sq=sum(m(up[k],Ri[k]) for k in Ri)
    E={}
    for a,b in [(0,0),(1,1),(2,2),(3,3),(1,2)]:
        S={}
        for c in R4:
            s={}
            if (c,a,b) in T: add(s,0,d(T[c,a,b],c))
            for f in R4:
                if (f,c,c) in G and (f,a,b) in T: add(s,0,-m(G[f,c,c],T[f,a,b]))
                if (f,c,a) in G and (c,f,b) in T: add(s,0,-m(G[f,c,a],T[c,f,b]))
                if (f,c,b) in G and (c,a,f) in T: add(s,0,-m(G[f,c,b],T[c,a,f]))
            if 0 in s: add(S,0,m(gi[c],s[0]))
        for (c,e) in up:
            if (a,c,b,e) in Rm: add(S,0,2*m(g[a],m(Rm[a,c,b,e],up[c,e])))
        x=S[0]-Ri[a,b]
        if a==b: x=x-.5*m(g[a],sq)
        E[a,b]=x
    return E,Rs
def zjets(v):                          # Taylor coefficients in z of r,X,u from the static equations
    r=[v[0],v[1]];q=[v[2],v[3]];X=[v[4],v[5]]
    for n in range(D):                 # order n of (X r')'=q r/6, X''=2-q, q''=6(r r''-2r'^2)
        X.append(((2 if n==0 else 0)-q[n])/((n+1)*(n+2)))
        rhs=sum(q[i]*r[n-i] for i in range(n+1))/6
        s=sum(X[i]*r[n+2-i]*(n+2-i) for i in range(1,n+2))*(n+1)
        r.append((rhs-s)/((n+1)*(n+2)*X[0]))
        q.append(6*(sum(r[i]*r[n+2-i]*(n+2-i)*(n+1-i) for i in range(n+1))-2*sum(r[i+1]*(i+1)*r[n-i+1]*(n-i+1) for i in range(n+1)))/((n+1)*(n+2)))
    return np.array(r[:D+1]),np.array(X[:D+1])
def ser(a,b): return np.array([sum(a[i]*b[n-i] for i in range(n+1)) for n in range(D+1)])
def sinv(a):
    x=np.zeros_like(a);x[0]=1/a[0]
    for n in range(1,D+1): x[n]=-sum(a[i]*x[n-i] for i in range(1,n+1))/a[0]
    return x
TH=1.1
def angular(l):                         # sin^2(theta) and the Legendre polynomial at theta=TH+x
    s=np.array([math.sin(TH+j*math.pi/2)/math.factorial(j) for j in range(D+1)]);c=np.array([math.cos(TH+j*math.pi/2)/math.factorial(j) for j in range(D+1)])
    L=[np.eye(D+1)[0],c]
    for n in range(1,l): L.append(((2*n+1)*ser(c,L[-1])-n*L[-2])/(n+1))
    return ser(s,s),L[l]
def matrices(data,l):
    N=len(data);B=N*15;rj=[];Xj=[]
    for v in data: a,b=zjets(v);rj.append(a);Xj.append(b)
    s2,Y=angular(l);J=lambda:np.zeros((2,len(mon),B))
    g=[J() for _ in range(4)]; uj=[]
    for i in range(N):
        r2=ser(rj[i],rj[i]);A=[-ser(r2,Xj[i]),ser(r2,sinv(Xj[i])),r2]
        uj.append(data[i][6]*sinv(rj[i]))
        for w in range(15):
            b=i*15+w;f,k=divmod(w,5)
            for (p,q),n in ix.items():
                for a in range(4):
                    bz=A[min(a,2)]; an=s2 if a==3 else np.eye(D+1)[0]
                    g[a][0,n,b]=bz[p]*an[q]
                    if f==min(a,2) and p>=k: g[a][1,n,b]=bz[p-k]*ser(an,Y)[q]
    E,Rs=tensors(g); o=lambda x:x[1,0].reshape(N,3,5); G0=[x[0,0] for x in g]
    res=max(abs(E[a,a][0,0]/G0[a]).max() for a in range(4))
    Y0,Y1,Y2=Y[0],Y[1],2*Y[2]
    rows=[o(E[0,0]/G0[0])/Y0,o(E[1,1]/G0[1])/Y0,(o(E[2,2]/G0[2])+o(E[3,3]/G0[3]))/(2*Y0),o(Rs)/Y0]
    if l: rows+= [o(E[1,2]/np.sqrt(G0[1]*G0[2]))/Y1,(o(E[2,2]/G0[2])-o(E[3,3]/G0[3]))/(Y2-Y1/math.tan(TH))]
    return np.array(rows),np.array(uj),res
def smallest(data,l,nb,b,change=0):
    M,uj,res=matrices(data,l);N=len(data);ne=len(M);nf=3 if l else 2
    if change: M[1,:,:,0]*=1+change     # control: H0 enters the rr equation with a wrong factor
    A=np.zeros((ne*N,nf*nb));V=np.zeros((N,nb))
    for i in range(N):
        u=uj[i];x=2*u;x[0]-=1;T=[np.eye(D+1)[0],x]
        for n in range(2,nb): T.append(2*ser(x,T[-1])-T[-2])
        ub=np.eye(D+1)[0];w=u if b>=0 else sinv(u)
        for _ in range(abs(b)): ub=ser(ub,w)
        fac=data[i][0]**2/u[0]**b
        for n in range(nb):
            ps=ser(ub,T[n]);V[i,n]=T[n][0]
            for f in range(nf): A[np.arange(ne)*N+i,f*nb+n]=fac*(M[:,i,f,:]@ps)
    R=np.kron(np.eye(nf),np.linalg.inv(np.linalg.qr(V)[1]));A=A@R
    if l:
        row=np.zeros(nf*nb);row[:nb]=1;row[nb:2*nb]=-1;A=np.vstack([A,1e3*(row@R)])
    return np.linalg.svd(A,compute_uv=False)[-2:][::-1],res
def holes(exe,N,ps):
    L=subprocess.run([exe,"background",str(N)]+[str(p) for p in ps],capture_output=True,text=True,check=True).stdout.split("\n");out=[];i=0
    while i<len(L) and L[i].strip():
        p,k,s=L[i].split();out.append((float(p),float(k),int(s),[list(map(float,L[i+1+j].split()))+[float(p)] for j in range(N)]));i+=N+1
    return out
bad=0
def test(ok,t):
    global bad
    print(f"  {t:<96}{'ok' if ok else 'FAILED'}",flush=True);bad|=not ok
def rows(exe,l,N,nb,b,ps,change=0):
    r=[]
    for p,k,s,d in holes(exe,N,ps):
        v,res=smallest(d,l,nb,b,change);r.append(v[0])
        print(f"  l={l} points {N} polynomials {nb} b={b:+d} {'Schwarzschild' if s else 'second hole  '} m r_h={p:.6f}  smallest {v[0]:.3e} next {v[1]:.3e}  background error {res:.0e}",flush=True)
        if not res<1e-4: test(False,"the background solves the field equations")
    return r
if __name__=="__main__":
    exe=sys.argv[1] if len(sys.argv)>1 else "./rotation";P1=.9770631
    print("1. controls");a=rows(exe,0,24,16,1,[-.8,-.876160402,-.95]);test(a[1]<2e-3 and min(a[0],a[2])>.05,"l=0: the static perturbation of Schwarzschild is found at p_* and only there")
    a=rows(exe,2,24,16,-2,[-.6,-.876160402,-1.5]);test(max(a)<1e-7,"l=2 with growth r^2: the tidal field on Schwarzschild is found")
    a=rows(exe,2,24,16,-2,[-.6,-.876160402,-1.5],.05);test(min(a)>1e-4,"the same with a changed coefficient (5 per cent): not found")
    print("2. the second hole at p_1: l=2 with four resolutions, l=4, 6, 8 with one");a=[]
    for N,nb in((16,10),(24,16),(36,24),(48,32)): a+=rows(exe,2,N,nb,2,[P1])
    for l in(4,6,8): a+=rows(exe,l,24,16,2,[P1])
    test(min(a)>.5,"no number close to 0 at p_1")
    print("3. l=2 and l=4 at other radii");a=rows(exe,2,36,24,2,[.7,.8,.86,.9,.95,1,1.1,1.3,1.6,2])+rows(exe,4,24,16,2,[.7,.9,1.1,2]);test(min(a)>.5,"no number close to 0")
    print("RESULT FAILED" if bad else "RESULT ALL CHECKS PASSED");sys.exit(bad)
