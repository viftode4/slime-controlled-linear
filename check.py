import sys,random
sys.path.insert(0,''+__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'compiler')+'')
from controlled_linear import compile_controlled_linear
from quadratic_direction import independent_rows
def rank(rows):return len(independent_rows([r for r in rows if r]))
def apply(rows,x):
    y=0
    for i,r in enumerate(rows):y|=((r&x).bit_count()&1)<<i
    return y
random.seed(7);bad=0;tot=0;tight=0
for n in range(1,9):
    for _ in range(60 if n>5 else 150):
        while True:
            rows=[random.randrange(1<<n) for _ in range(n)]
            if len(independent_rows(rows))==n:break
        if random.random()<.5: # bias toward low rank(L-I)
            for _ in range(random.randrange(1,4)):
                u=random.randrange(1,1<<n);f=random.randrange(1<<n)
                if bin(f&u).count('1')%2==0:  # transvection x -> x + f(x)u invertible
                    rows=[ (r ^ (f if (u>>i)&1 else 0)) for i,r in enumerate(rows)]
            if len(independent_rows(rows))!=n:continue
        gates=compile_controlled_linear(rows)
        t=sum(len(g)==3 for g in gates);r=rank([rows[i]^(1<<i) for i in range(n)])
        for b in(0,1):
            for x in range(1<<n):
                s=b|(x<<1)
                for g in gates:
                    if len(g)==2:
                        if s>>g[0]&1:s^=1<<g[1]
                    elif (s>>g[0]&1) and (s>>g[1]&1):s^=1<<g[2]
                want=b|((apply(rows,x) if b else x)<<1)
                if s!=want:bad+=1
        tot+=1;tight+=(t==r)
        if t!=r:print("count!=rank",n,t,r)
print("circuits",tot,"functionally wrong",bad,"toffoli==rank(L-I)",tight)
