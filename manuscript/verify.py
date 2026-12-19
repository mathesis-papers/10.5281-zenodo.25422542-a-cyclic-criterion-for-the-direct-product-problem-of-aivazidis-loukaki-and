from itertools import product
from fractions import Fraction as F
from math import prod, factorial, gcd

def weight(t):
    return F(factorial(t), t**t)

def run(a,b,second=False):
    n,m=prod(a),prod(b)
    def dihedral(A,B,mod):
        u,i=A
        v,j=B
        return tuple((x+(-1)**i*y)%z for x,y,z in zip(u,v,mod)),i^j
    def elements(mod,flag=True):
        return list(product(product(*map(range,mod)),range(1+int(flag))))
    X=list(product(elements(a),elements(b,second)))
    idx={x:i for i,x in enumerate(X)}
    T=[[idx[(dihedral(x,u,a),dihedral(y,v,b))] for u,v in X] for x,y in X]
    G=set(range(len(X)))
    def closure(H,g):
        S=set(H)
        Q=[g]
        while Q:
            x=Q.pop()
            if x in S:continue
            S.add(x)
            Q.extend(T[x][h] for h in S if T[x][h] not in S)
            Q.extend(T[h][x] for h in S if T[h][x] not in S)
        return frozenset(S)
    todo=[frozenset({0})]
    seen=set(todo)
    for H in todo:
        for g in G-H:
            U=closure(H,g)
            if U not in seen: todo.append(U);seen.add(U)
    def prob(H):
        L={frozenset(T[g][h] for h in H) for g in G}
        R={frozenset(T[h][g] for h in H) for g in G}
        # Count perfect matchings by weighted subset DP on each connected component.
        p=F(1)
        while L:
            x=L.pop()
            rr=[y for y in R if x&y]
            ll=[z for z in L if z&rr[0]]+[x]
            L.difference_update(ll)
            R.difference_update(rr)
            assert len(ll)==len(rr)
            dp={0:1}
            for row in ll:
                d={}
                for mask,count in dp.items():
                    for j,col in enumerate(rr):
                        bit=1<<j
                        if not mask&bit:d[mask|bit]=d.get(mask|bit,0)+count*len(row&col)
                dp=d
            p*=F(sum(dp.values()),len(H)**len(ll))
        return p
    P={H:prob(H) for H in seen}
    best=min(P.values())
    minimizers={H for H in P if P[H]==best}
    candidates=set()
    for i,(g,k) in enumerate(X):
        H=closure({0},i)
        q=len(H)
        if q==1: continue
        prime=next(d for d in range(2,q+1) if q%d==0)
        powers=[1]
        while powers[-1]<q: powers.append(prime*powers[-1])
        if powers[-1]!=q: continue
        candidates.add(H)
        if not i or g==X[0][0] or k==X[0][1]: continue
        orbit=[0]
        for _ in range(q): orbit.append(T[orbit[-1]][i])
        def count(coord,mod,flag,s,u):
            v=X[orbit[s]][coord]
            w=X[orbit[s*u%q]][coord]
            return sum(dihedral(x,v,mod)==dihedral(w,x,mod)
                       for x in elements(mod,flag))
        counts=[]
        for m0 in powers:
            s=q//m0
            counts.append(sum(count(0,a,True,s,u)*count(1,b,second,s,u)
                              for u in range(m0) if gcd(u,m0)==1))
        counts.append(0)
        expected=F(1)
        for m0,c,d in zip(powers,counts,counts[1:]):
            t=q//m0
            assert c>=d and (c-d)%(q*t)==0
            expected*=weight(t)**((c-d)//(q*t))
        assert expected==P[H]
    assert minimizers<=candidates
    if second:
        assert n==m==3
        assert P[frozenset({0,idx[(((0,),1),((0,),1))]})]==F(1,256)
    else:
        assert best==F(1,2**((n-1)*m//2))
        expected={closure({0},i) for i,((x,r),y) in enumerate(X) if r and T[i][i]==0}
        assert minimizers==expected
    print(a,b,second,len(seen),best,len(minimizers))
print("A B second_dihedral subgroups minimum minimizers")
for a,b in [((3,),(i,)) for i in (1,2,3,4,5,6)]+[((3,),(2,2)),((5,),(2,)),((5,),(5,)),((9,),(3,)),((3,3),(3,))]:run(a,b)
run((3,),(3,),True)

def check_core():
    group=list(product(range(4),range(4),range(8)))
    def mul(g,h):
        a,b,i=g
        c,d,j=h
        for _ in range(i%4):
            c,d=d,(c+2*d)%4
        return ((a+c)%4,(b+d)%4,(i+j)%8)
    one=group[0]
    inv={g:next(h for h in group if mul(g,h)==one) for g in group}
    values={}
    for g in group:
        H={one}
        x=g
        while x!=one:
            H.add(x)
            x=mul(g,x)
        H=frozenset(H)
        if H in values: continue
        core=set(H)
        unseen=set(group)
        v=F(1)
        while unseen:
            x=next(iter(unseen))
            dc={mul(mul(h,x),k) for h in H for k in H}
            unseen-=dc
            v*=weight(len(dc)//len(H))
        for x in group:
            core.intersection_update(mul(mul(x,h),inv[x]) for h in H)
        values[H]=(len(H)//len(core),v)
    witness=frozenset((i,0,0) for i in range(4))
    assert values[witness]==(4,F(3,64)**4)
    small=[v for j,v in values.values() if j<=2]
    assert min(small)==F(1,2**16)>values[witness][1]
    print("Cyclic subgroups including identity, core index <= 2 count, restricted minimum, witness")
    print(len(values),len(small),min(small),values[witness][1])

check_core()
