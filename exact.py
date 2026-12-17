"""Independent small-copy, counting and arithmetic checks. No circuit simulation."""
from itertools import permutations
from math import comb
from sympy.utilities.iterables import partitions
from sympy import Matrix, Rational as F, eye, symbols, cancel

assert __debug__

def loops(p):
    left = set(range(len(p)))
    sizes = []
    while left:
        i, s = min(left), 0
        while i in left:
            left.remove(i)
            s += 1
            i = p[i]
        sizes.append(s)
    return sizes

def product(p, q):
    return tuple(p[j] for j in q)

def twirls(k, n, d):
    perms = list(permutations(range(k)))
    dims = lambda p, r: r ** len(loops(p))
    swap = (1, 0, *range(2, k))
    # Project the two observables against every permutation separately.
    inv = lambda p: tuple(p.index(i) for i in range(k))
    gram = Matrix([[dims(product(inv(p), q), n) for q in perms] for p in perms])
    scalar = Matrix([dims(p, d) for p in perms])
    centered = Matrix([dims(product(swap, p), d) for p in perms])-scalar/d
    a, b = gram.inv()*scalar, gram.inv()*centered
    if k == 2:
        # One-wire swap, calculated on individual wire loops.
        wire = gram.inv()*Matrix([dims(p, d)*dims(product(swap, p), d) for p in perms])
        assert list(wire) == [F(d, n+1)]*2
    # Regular representation: check all eigenvalues, keeping swap(12) parity.
    def regular(p):
        j = [perms.index(product(p, q)) for q in perms]
        return eye(len(perms))[:, j].T
    total = sum((x*regular(p) for x, p in zip(a, perms)), 0*eye(len(perms)))
    S = regular(swap)
    assert S*total == total*S and total == total.T
    spectrum = [sorted(set((total*(eye(len(perms))+sign*S)/2).eigenvals())-{0})
                for sign in [1, -1]]
    # Contract against an arbitrary density matrix (formal traces t2,t3).
    def avg(c):
        return sum(x*monomial(p) for x,p in zip(c,perms))
    def monomial(p):
        z = 1
        for j in loops(p):
            z *= T[j]
        return z
    return avg(a), avg(b), spectrum

t2,t3 = symbols('t2 t3')
T = [1,1,t2,t3]

for d in (2,3):
    n = d*d
    Z2, X, pair = twirls(2,n,d)
    Z3, XZ, triple = twirls(3,n,d)
    bp,bm = F(d*(d+1),n*(n+1)),F(d*(d-1),n*(n-1))
    u,v = bp*F(d+2,n+2),bm*F(d-2,n-2)
    h = F(d*(n-1),n*(n*n-1))
    assert pair == [[bp],[bm]] and triple == [[h,u],sorted({h,v}-{0})]
    pure = {t2:1,t3:1}
    U = t2-F(1,n)
    V = t3-3*t2/n+F(2,n*n)
    assert Z2.subs(pure)==bp and Z3.subs(pure)==u
    assert cancel(Z2-F(1,n)-F(d*(n-d),n*(n*n-1))*U)==0
    assert cancel(X-U/(n+1))==0
    slope = (F(d+2,n+2)-F(1,d))*F(n,n-2)
    assert cancel(XZ-X/d-slope*V/(n+1))==0
    # Check the extremal inequality on a rational simplex grid.
    cnt = 0
    for counts in partitions(16,m=n):
        c = [j for j,r in counts.items() for _ in range(r)]
        c.extend([0]*(n-len(c)))
        s2,s3 = sum(i*i for i in c),sum(i**3 for i in c)
        gap = (n+1)*16*s2-n*s3-16**3
        assert gap==sum((x-y)**2*(16-x-y) for x in c for y in c)//2 >= 0
        cnt += 1
    assert X.subs(pure)*d*d > 1-F(1,d)  # wrong: divide by mean Z squared
    assert XZ.subs(pure)>X.subs(pure)/d  # wrong: factor X and Z
    print('d',d,'Gram:',X,XZ,'spectra',triple,'grid',cnt)


    delta = F((d+1)**2,(n+1)**2)-F(1,n)
    los = (X.subs(t2,delta+F(1,n))*(bp/u)**2)/(n*bp)**2
    keep = min(x[0]**3/max(y)**2 for x,y in zip(pair,triple))
    low = keep**2*(1-F(2*d,n+1))
    noise = n*Z2.subs(t2,delta+F(1,n))-1
    assert (los,low,noise)=={2:(F(11,320),F(125,2916),F(11,375)),
                              3:(F(1331,81000),F(125,1152),F(11,1000))}[d]
    print('mean deficit',los,'retained fraction',keep,'purity deficit',low,'variance',noise)
    s = n-d
    # Direct integral of reciprocal against the integer beta density.
    def beta(a,b):
        return sum((-1)**i*F(comb(b-1,i),a+i) for i in range(b))
    inv = beta(d-1,s)/beta(d,s)
    cost = (d*inv-1)/(n-1)
    assert inv==d+1 and cost>1 and cost==1+F(d,n-1)
    eps,f = {2:(F(1,12),F(7,16)),3:(F(1,6),F(3,5))}[d]
    q = cost**3*(1-(1-eps*s/n)**2)
    assert q=={2:F(5875,15552),3:F(22627,41472)}[d]
    assert min(f-q,1-F(1,d)-f)>F(1,20)
    assert eps**(2*s*d)=={2:F(1,12**8),3:F(1,6**36)}[d]
    print('filter cost',cost,'joint base',q,'threshold',f)


    # Distribution-free extremal tail and exact dimension counts.
    for k in range(1,201):
        j = int(f*k)
        dim = sum(comb(k,i)*(d-1)**i for i in range(j+1))
        tail = sum(comb(k,i)*int(q.p)**i*int(q.q-q.p)**(k-i) for i in range(j+1,k+1))
        # (199/200)^k is even smaller than exp(-k/200).
        assert dim*200**k <= (199*d)**k
        assert tail*200**k <= (199*int(q.q))**k
    print('integer tails, k=1..200 OK')

sets = 0
for m in range(1,257):
    L = 2*m
    odd = {i:{i,i+1} for i in range(1,L,2)}
    even = {i:{i,i+1} for i in range(2,L,2)}
    full = [i for i,w in even.items() if max(w)<=m]
    idle = set(range(1,m+1))-set().union(*even.values())
    cut = [i for i,w in even.items() if min(w)<=m<max(w)]
    assert (len(full),len(full)+len(idle)+len(cut))==((m-1)//2,1+m//2)
    assert len(cut)==int(m%2==0)
    saved = [w for i,w in even.items() if i!=m and w & {m,m+1}]
    assert len(saved)==(2 if m%2 and m>1 else 0)
    sources = {i:set().union(*(a for a in odd.values() if w&a)) for i,w in even.items()}
    touch = {i:{k for k,w in even.items() if w&a} for i,a in sources.items()}
    assert all(i in touch[i] and len(touch[i])<=3 for i in full)
    first = list(even)[::2]
    assert len(first)==L//4 and len(set().union(*(sources[i] for i in first)))==4*len(first)
    targets = full[::2]
    assert len(targets)==(len(full)+1)//2
    if m<=48:
        for mask in range(2**len(targets)):
            held = [x for i,x in enumerate(targets) if mask>>i&1]
            delayed = set().union(*(sources[x] for x in held))
            todo = {i for i,w in even.items() if w&delayed}
            assert len(delayed)==4*len(held) and set(held)<=todo and len(todo)<=3*len(held)
            sets += 1
print('lengths 2..512 and',sets,'subsets through L=96 OK')

