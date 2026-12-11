import itertools,collections
N=3
S=range(8)
gates=[]
for c in range(3):
    for t in range(3):
        if c!=t:gates.append((0,(c,t)))
for t in range(3):
    c=[w for w in range(3) if w!=t];gates.append((1,(c[0],c[1],t)))
for t in range(3):gates.append((0,(None,t)))
def ap(perm,g):
    out=[]
    for s in perm:
        k=g[1]
        if len(k)==2:
            c,t=k
            if c is None:s^=1<<t
            elif s>>c&1:s^=1<<t
        else:
            if s>>k[0]&1 and s>>k[1]&1:s^=1<<k[2]
        out.append(s)
    return tuple(out)
start=tuple(S);dist={start:0};dq=collections.deque([start])
while dq:
    p=dq.popleft();d=dist[p]
    for g in gates:
        q=ap(p,g);nd=d+g[0]
        if q not in dist or nd<dist[q]:
            dist[q]=nd
            (dq.appendleft if g[0]==0 else dq.append)(q)
print(len(dist),max(dist.values()))
import sys
sys.path.insert(0,''+__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'compiler')+'')
from quadratic_direction import independent_rows
res=[]
for rows in itertools.product(range(4),repeat=2):
    if len(independent_rows(list(rows)))!=2:continue
    perm=[]
    for s in S:
        b=s&1;x=s>>1
        if b:
            y=sum(((rows[i]&x).bit_count()&1)<<i for i in range(2));x=y
        perm.append(b|x<<1)
    r=len(independent_rows([r for r in [rows[i]^(1<<i) for i in range(2)] if r]))
    res.append((rows,dist[tuple(perm)],r))
print(res)
