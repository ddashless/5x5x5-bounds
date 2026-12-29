# Replays e2e output on a sticker model built from coordinates. Checks step limits 22 and 30, edges paired, centres of each axis on their own two faces.
import sys, itertools
S=[(p,ax,1 if p[ax]>0 else -1) for p in itertools.product(range(-2,3),repeat=3) for ax in range(3) if abs(p[ax])==2]
ix={s:i for i,s in enumerate(S)}
def rv(v,ax,q):
    v=list(v)
    for _ in range(q): a,b=(ax+1)%3,(ax+2)%3; v[a],v[b]=-v[b],v[a]
    return tuple(v)
def rs(s,ax,q):
    p,n,g=s; e=[0,0,0]; e[n]=g; e=rv(e,ax,q); k=next(i for i in range(3) if e[i]); return (rv(p,ax,q),k,e[k])
T={}
def turn(m):
    if m not in T:
        ax,side,q,w=m; T[m]=[ix[rs(s,ax,q)] if s[0][ax]*side>=(1 if w else 2) else i for i,s in enumerate(S)]
    return T[m]
wing=[i for i,(p,a,g) in enumerate(S) if sorted(map(abs,p))==[1,2,2]]
mid={i:ix[(tuple(0 if abs(c)==1 else c for c in S[i][0]),S[i][1],S[i][2])] for i in wing}
cen=[i for i,(p,a,g) in enumerate(S) if sorted(map(abs,p)) in ([0,1,2],[1,1,2])]
assert len(wing)==48 and len(cen)==48
fl=lambda p:tuple(0 if abs(c)==1 else c for c in p)
def own(st,axes): return all(S[st[i]][1]==S[i][1] for i in cen if S[i][1] in axes)
n=0;m1=m2=0;bad=0
for l in open(sys.argv[1]):
    t=l.split(); st=list(range(150)); cur=None; c={'S':0,'A':0,'B':0}
    for x in t:
        if x in 'SABE':
            if x=='A': assert own(st,(1,)) and not own(st,(0,1,2))
            if x=='B': assert own(st,(0,1,2)), 'centres after step 3'
            cur=x; continue
        if ',' not in x: bad+=1; print(x); break
        m=tuple(map(int,x.split(',')))
        if cur=='B': assert m[3]==0 and (m[0]!=2 or m[2]==2) or m[3]==1 and m[2]==2
        tr=turn(m); st=[tr[a] for a in st]; c[cur]+=1
    else:
        assert cur=='E' and own(st,(0,1,2)); assert c['A']<=22 and c['B']<=30
        assert all(S[st[w]][1:]==S[st[k]][1:] and fl(S[st[w]][0])==S[st[k]][0] for w,k in mid.items()),'not paired'
        n+=1; m1=max(m1,c['A']); m2=max(m2,c['B'])
print('cubes solved to paired edges with centres on their own axes:',n,'longest steps 2+3:',m1,'longest steps 4+5:',m2,'failed:',bad)
