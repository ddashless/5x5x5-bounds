# Checks that the saved logs cover every case of steps 2 to 6 with nothing left open. It does not repeat the search.
import re
r=lambda f:open('logs/'+f).read()
t=re.findall(r'^T 22 part (\d+)/16: open (\d+) in (\d+) positions',r('j23.22.log'),re.M)
part={int(a):(int(b),int(c)) for a,b,c in t}
assert sorted(part)==list(range(16)) and sum(c for _,c in part.values())==12002955
left=set(map(int,r('left22.txt').split())); last=set(map(int,r('l1.txt').split()))
assert len(left)==207
m=re.search(r'positions still open (\d+):([ \d]*)',r('left22.out')); assert set(map(int,m[2].split()))==last and int(m[1])==len(last)
assert re.search(r'^T 22 part 0/1: open 0 in %d positions'%len(last),r('l1.out'),re.M)
print('steps 2+3: 12,002,955 cases in 16 parts;',len(left),'solved in a second run,',len(last),'of them in a third; 0 open')
n=[int(x) for x in re.findall(r'^X to do (\d+)[^\n]*\n(?:short[^\n]*\n)?T 29: open 0,',r('j45t.29.log'),re.M)]  # parts that ran to the end; two parts were restarted
assert sorted(n)==[920840]*5+[920841]*3; print('steps 4+5:',sum(n),'cases in 8 parts, 0 open')
assert re.search(r'within 33: 117649000000 of 117649000000, open 0 .*\nRADIUS <= 33',r('full8.out')); print('step 6: 117,649,000,000 positions, 0 open within 33')
c=lambda f:open('check/logs/'+f).read()
v=re.findall(r'^== part (\d+)/200\n(?:.*\n)*?C: positions (\d+), solutions \d+, not finished (\d+)',c('full23.log'),re.M)
opened=re.findall(r'^open: (\d+) ',c('full23.log'),re.M)
assert [int(x[0]) for x in v]==list(range(200)) and sum(int(x[1]) for x in v)==12002955 and sum(int(x[2]) for x in v)==len(opened)==2
for o in opened: assert 'positions 1, ' in c('one%s.out'%o) and 'not finished 1' not in c('one%s.out'%o)
w=re.findall(r'^== part (\d+)/32\n(?:.*\n)*?X to do (\d+),.*\nC: .* open (\d+)$',c('full45.log'),re.M)
assert [int(x[0]) for x in w]==list(range(32)) and sum(int(x[1]) for x in w)==7366723 and not any(int(x[2]) for x in w)
z=c('c6_full.out'); h=[tuple(map(int,x.split(':'))) for x in z.split('of rows):')[1].split()]
assert 'entries not confirmed 0,' in z and sum(b for _,b in h)==1514387*4900 and max(h)[0]==33
print('checks with separate code: steps 2+3 200 parts, 2 positions closed by longer runs; steps 4+5 32 parts, 0 open; step 6 0 entries not confirmed')
print('12 + 22 + 29 + 33 + 20 =',12+22+29+33+20)

# 113: steps 2+3 within 21 and steps 4+5 within 27 for the positions that are not left out
def cover(f): return {int(a):int(b) for a,b in re.findall(r'^dist (\d+) classes \d+ left out \d+ to check (\d+) ',r(f),re.M)}
def parts(t):  # {distance: {part: text}}, and every distance must have parts 0 to n-1
    out={}
    for d,i,n,x in re.findall(r'^== distance (\d+) part (\d+)/(\d+)\n((?:(?!== distance).*\n?)*)',t,re.M): out.setdefault(int(d),{})[int(i)]=x; out[int(d)].setdefault('n',int(n))
    for d,p in out.items(): n=p.pop('n'); assert sorted(p)==list(range(n)),d
    return out
c2,c4=cover('cov2.out'),cover('cov4.out'); assert 'both left out: 0' in r('cov2.out') and 'both left out 0' in r('cov4.out')
P=parts(r('t23.21.log')); assert set(P)==set(c2)
for d,p in P.items():
    h=[re.match(r'T 21 dx %d: classes (\d+), here (\d+),'%d,x) for x in p.values()]
    assert {int(m[1]) for m in h}=={c2[d]} and sum(int(m[2]) for m in h)==c2[d]
    assert all(re.search(r'^T23 T 21 dx %d K \d+ part \d+/\d+ complete: x done (\d+) of \1,'%d,x,re.M) and re.search(r'^FINAL .*, open 0$',x.rstrip().split('\n')[-1]) for x in p.values())
A,B=parts(r('anc.27a.log')),parts(r('anc.27b.log')); assert set(A)=={10,11} and set(B)=={12,13}
full={10:6160993,11:14842973}
for d,p in {**A,**B}.items():
    h=[re.match(r'target 27 distance %d; nodes at %d: (\d+) .* at 5: (\d+); tops here (\d+);'%(d,d),x) for x in p.values()]
    assert {int(m[1]) for m in h}=={full.get(d,c4[d])} and sum(int(m[3]) for m in h)==int(h[0][2])
    assert all(re.search(r'^T 27 distance %d part %d/%d: open 0,'%(d,i,len(p)),x,re.M) for i,x in p.items())
print('113: steps 2+3 within 21, %d positions in 137 parts, 0 open; steps 4+5 within 27, 46 parts, 0 open'%sum(c2.values()))
assert sum(map(len,P.values()))==137 and sum(map(len,A.values()))+sum(map(len,B.values()))==46
for f,cv,line,n in (('w23',c2,r'^W23 T 21 distance %d part %d/%d: x (\d+), open x 0 ',121),('w45',c4,r'^W45 T 27 distance %d part %d/%d: X (\d+), open pairs 0,',80)):
    q=parts(c({'w23':'w23.21.log','w45':'w45.27.log'}[f])); assert set(q)==set(cv) and sum(map(len,q.values()))==n
    for d,p in q.items(): assert sum(int(re.search(line%(d,i,len(p)),x,re.M)[1]) for i,x in p.items())==cv[d]
    assert re.search(r'not smallest of class 0, nearer than \d+: 0, both ends left out 0',c(f+'.cover'))
print('113, checks with separate code: 121 and 80 parts, the same positions, 0 open')
print('12 + 21 + 27 + 33 + 20 =',12+21+27+33+20)
