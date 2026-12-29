# Independent check of the 5x5x5 centre words: sticker-level cube from coordinates, numpy, no code shared with c5.h.
# Rebuilds all words up to 2*H turns that keep every edge paired and start and end with a wide turn; compares with the stored list.
import itertools, sys, numpy as np
H=int(sys.argv[1]); path=sys.argv[2]
S=[(p,ax,1 if p[ax]>0 else -1) for p in itertools.product(range(-2,3),repeat=3) for ax in range(3) if abs(p[ax])==2]
ix={s:i for i,s in enumerate(S)}
def rv(v,ax,q):
    v=list(v)
    for _ in range(q): a,b=(ax+1)%3,(ax+2)%3; v[a],v[b]=-v[b],v[a]
    return tuple(v)
def rs(s,ax,q):
    p,n,g=s; e=[0,0,0]; e[n]=g; e=rv(e,ax,q); k=next(i for i in range(3) if e[i]); return (rv(p,ax,q),k,e[k])
def turn(ax,side,q,lim): return np.array([ix[rs(s,ax,q)] if s[0][ax]*side>=lim else i for i,s in enumerate(S)],dtype=np.int16)
mv=[(ax,s,q,2) for ax in range(3) for s in (1,-1) for q in (1,2,3)]+[(ax,s,2,1) for ax in range(3) for s in (1,-1)]
TR=np.array([turn(*m) for m in mv]); RIDE=np.array([turn(m[0],m[1],m[2],2) for m in mv]); WIDE=[m[3]==1 for m in mv]
n2=lambda p:sum(abs(c)==2 for c in p)
wing=np.array([i for i,(p,a,g) in enumerate(S) if n2(p)==2 and sorted(map(abs,p))==[1,2,2]])
cen=[i for i,(p,a,g) in enumerate(S) if n2(p)==1 and sum(map(abs,p))>2]
assert len(wing)==48 and len(cen)==48
# order of centre places used by the stored file: rebuilt here from its description only
order=[]
for ax in range(3):
    for k in range(2):
        for s in (1,-1):
            for i in range(4):
                v=[0,0,0]; v[ax]=2*s; v[(ax+1)%3]=1; v[(ax+2)%3]=1 if k else 0; order.append(ix[(rv(v,ax,i),ax,s)])
order=np.array(order); assert sorted(order)==sorted(cen); back=np.full(150,-1); back[order]=np.arange(48)
wb=np.full(150,-1); wb[wing]=np.arange(48)
one=np.arange(150,dtype=np.int16)[None]
st,ride=one,one; K=[];C=[];L=[]
for d in range(1,H+1):
    a=[];b=[]
    for j in range(24):
        if d==1 and not WIDE[j]: continue
        a.append(TR[j][st]); b.append(RIDE[j][ride])
    st=np.concatenate(a); ride=np.concatenate(b)
    k=np.empty((len(st),48),np.int8); r=wb[ride[:,wing]]; np.put_along_axis(k,r,wb[st[:,wing]].astype(np.int8),1)
    c=back[st[:,order]].astype(np.int8)
    _,u=np.unique(np.concatenate([k,c],1),axis=0,return_index=True)
    st,ride=st[u],ride[u]; K.append(k[u]);C.append(c[u]);L.append(np.full(len(u),d)); print('half',d,len(u),flush=True)
K=np.concatenate(K);C=np.concatenate(C);L=np.concatenate(L)
o=np.lexsort(K.T[::-1]); K,C,L=K[o],C[o],L[o]
brk=np.flatnonzero(np.r_[True,(K[1:]!=K[:-1]).any(1),True])
mac={}
def add(c,l):
    c=c.tobytes()
    if mac.get(c,99)>l: mac[c]=l
idk=np.arange(48)
for i,j in zip(brk[:-1],brk[1:]):
    if (K[i]==idk).all():
        # only words that also end with a wide turn are stored on their own; others come from an outer turn at the end
        for a in range(i,j): add(C[a],int(L[a]))
    if j-i<2: continue
    ci=C[i:j]; inv=np.argsort(ci,1).astype(np.int8)
    for a in range(j-i):
        r=inv[:, :][np.arange(j-i)[:,None],ci[a][None].repeat(j-i,0)]
        for b in range(j-i):
            if a!=b: add(r[b],int(L[i+a]+L[i+b]))
print('words found',len(mac))
raw=np.fromfile(path,dtype=np.uint8).reshape(-1,49); ref={r[:48].tobytes():int(r[48]) for r in raw}
bad=sum(1 for c,l in ref.items() if mac.get(c,99)>l); miss=sum(1 for c in mac if c not in ref); dif=sum(1 for c,l in ref.items() if mac.get(c,l)!=l)
print('stored',len(ref),'stored words not confirmed at their length',bad,'found here but not stored',miss,'different length',dif)
