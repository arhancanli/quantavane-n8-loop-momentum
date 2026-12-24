"""The 16 coefficients that line.cpp could not decide are zero: exact integers, truncated in the variables with small exponents. Reads the output of line.cpp from the file line.log."""
import re, itertools as it
def forms(k):
    f=[];b=[]
    for e in it.product((0,1,-1),repeat=k):
        z=[i for i in e if i]
        if not z: b+=[(0,)*k]*(2**k//2); continue
        if z[0]<0: continue
        (f if len(z)%2 else b).extend([e]*2**(k-len(z)))
    return f,b
bad=0; seen=0
f,b=forms(4)
def cone(ci,R,U,big):
    global bad,seen
    small=[i for i in range(4) if i!=big]; cap=[max(u[1+i] for u in U) for i in small]
    def run(L):
        P={(0,0,0,0):1}  # exponents small1..3, big ; s exponent implied
        for e in L:
            v=[sum(a*c for a,c in zip(e,r)) for r in R]; v=[-x for x in v] if any(x<0 for x in v) else v; assert min(v)>=0
            q={}
            for i in range(4):
                for j in range(4):
                    if v[i]*v[j]:
                        k=[0]*4
                        for h in (i,j): k[small.index(h) if h!=big else 3]+=1
                        q[tuple(k)]=q.get(tuple(k),0)+v[i]*v[j]
            N=dict(P)
            for k,x in P.items():
                for d,c in q.items():
                    n=(k[0]+d[0],k[1]+d[1],k[2]+d[2],k[3]+d[3])
                    if n[0]<=cap[0] and n[1]<=cap[1] and n[2]<=cap[2]: N[n]=N.get(n,0)+c*x
            P=N
        return P
    F,B=run(f),run(b); assert len(f)==len(b)==64
    for u in U:
        seen+=1; bad+=F.get((*(u[1+i] for i in small),u[1+big]),0)!=B.get((*(u[1+i] for i in small),u[1+big]),0)
    for u in U:
        k=tuple(u[1+i] for i in small)+(u[1+big],); print(' cone',ci,'s^%d t%s'%(u[0],u[1:]),'A_F',str(F.get(k,0))[:14]+'..','D =',F.get(k,0)-B.get(k,0))
    neg=[(k,F.get(k,0)-B.get(k,0)) for k in set(F)|set(B) if F.get(k,0)<B.get(k,0)]; print(' in this truncation',len(F),'monomials, negative',len(neg)); bad+=len(neg)
und=[];
for l in open('line.log'):
    m=re.match(r'\s+UNDECIDED s\^(\d+) t\^\((\d+) (\d+) (\d+) (\d+)\)',l)
    if m: und.append(tuple(map(int,m.groups()))); continue
    m=re.match(r'cone (\d+) rays (\d{4}) (\d{4}) (\d{4}) (\d{4})',l)
    if m:
        if und:
            R=[tuple(map(int,x)) for x in m.groups()[1:]]; big=max(range(4),key=lambda i:und[0][1+i]); cone(m.group(1),R,und,big)
        und=[]
good=bad==0 and seen==16; print('RESULT ALL CHECKS PASSED' if good else 'RESULT OPEN'); raise SystemExit(not good)
