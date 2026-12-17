"""Independent tensor checks; simulations illustrate formulas, not asymptotic proofs."""
import numpy as np
from itertools import combinations

assert __debug__
rng = np.random.default_rng(271828)
I = np.eye

def gaussian(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)

def haar(r,c):
    q,rr = np.linalg.qr(gaussian((r,c)))
    ph = np.diag(rr)
    return q*(ph/abs(ph))

def forced(d,right):
    # Deliberately enter the rare set. Square root on the zero-wire rows.
    g = np.arange(d)*(d if right else 1)
    b = np.delete(np.arange(d*d),g)
    w = haar(d*d,d)
    eps = {2:1/12,3:1/6}[d]
    w[b] *= np.sqrt(eps)
    a = w[b].conj().T@w[b]
    vals,vecs = np.linalg.eigh(I(d)-a)
    assert vals.min()>=1-eps-1e-12
    w[g] = haar(d,d)@(vecs*np.sqrt(vals))@vecs.conj().T
    assert np.linalg.norm(w.conj().T@w-I(d))<1e-12
    return w

def act(x,op,i):
    axes = (i,i+1)
    y = np.moveaxis(x,axes,(0,1))
    return np.moveaxis((op@y.reshape(len(op),-1)).reshape(y.shape),(0,1),axes)

def norm(x):
    return np.linalg.norm(x.ravel())

def circuit(d,L,select):
    n = d*d
    m = L//2
    # Zero-based start wires. Select only full interior gates on the left.
    choices = list(range(1,m-1,4)) if select else []
    y = np.zeros((d,)*L,complex)
    y.flat[0] = 1
    odd = list(range(0,L-1,2))
    even = list(range(1,L-1,2))
    log1 = log2 = 0.
    for layer in range(L):
        special = choices if layer==L-1 else []
        src = {i+u for i in special for u in (-1,1)}
        deferred = [i for i in even if i-1 in src or i+1 in src]
        A = [haar(n,d).conj().T for _ in range(L-1)]
        W = [forced(d,i+1 in special) if i in src else haar(n,d) for i in range(L-1)]
        # Reference: direct physical gates. Alternative: use |a,0> for each slot.
        ref = y.copy()
        for i in odd+even:
            ref = act(ref,W[i]@A[i],i)
        log1 += 2*np.log(norm(ref))
        ref /= norm(ref)
        pad = I(n)[:,::d]
        def step(i):
            nonlocal y,log2
            y = act(y,pad@A[i],i)
            log2 += 2*np.log(norm(y))
            y /= norm(y)
        def emit(i):
            nonlocal y
            y = act(y,W[i]@pad.T,i)
        for i in odd:
            step(i)

        if not special:
            left = set(odd)
            for i in even[::2]+even[1::2]:
                for j in (i-1,i+1):
                    if j in left:
                        emit(j)
                        left.remove(j)
                step(i)
                emit(i)
            for i in sorted(left):
                emit(i)
        else:
            for i in odd:
                if i not in src:
                    emit(i)
            for i in even:
                if i not in deferred:
                    step(i)
                    emit(i)
            for i in sorted(src):
                emit(i)
            before = y
            def apply(x):
                for i in deferred:
                    x = act(x,W[i]@A[i],i)
                return x
            def bad(x,i):
                v = W[i]@A[i][:,0]
                v /= norm(v)
                return act(x,I(n)-np.outer(v,v.conj()),i)
            raw = apply(before)
            for size in range(1,len(special)+1):
                for subset in combinations(special,size):
                    u,v = before,raw
                    for j in subset:
                        u = act(u,np.diag([0]+[1]*(n-1)),j)
                        v = bad(v,j)
                    assert norm(u)**2<=(2*{2:1/12,3:1/6}[d])**size+1e-12
                    q = apply(u)
                    assert norm(v)<=norm(q)+1e-12
                    for j in subset:
                        q = bad(q,j)
                    assert norm(q-v)<1e-12
            for i in deferred:
                step(i)
                emit(i)
        assert norm(ref-y)<1e-11 and abs(log1-log2)<1e-10
    p = np.linalg.svd(y.reshape(d**m,-1),compute_uv=False)**2
    M = d**(1+m//2)
    assert p[M:].sum()<1e-20 and abs(p.sum()-1)<1e-11
    return len(choices)


for d in [2,3]:
    lengths = list(range(2,(14 if d==2 else 8)+1,2))
    counts = [circuit(d,L,z) for z in [False,True] for L in lengths]
    print('wire order and norms d',d,'layers',4*sum(lengths),
          'max forced targets',max(counts))


# Probe the ball law on an ordinary quantile (not the extremely rare pair event).
for d in (2,3):
    n = d*d
    s = n-d
    trials = 24000
    w, _ = np.linalg.qr(gaussian((trials,n,d)))
    b = w[:,d:,:]
    gram = b.conj().transpose(0,2,1)@b
    a = np.linalg.eigvalsh(gram)[:,-1]
    # Column phases do not affect either diagnostic.
    z = a**(s*d)
    cdf = np.sort(z)
    assert np.max(abs(cdf-np.arange(trials)/trials))<0.02
    cut = 0.5**(1/(s*d))
    leak = np.trace(gram[a<cut],axis1=1,axis2=2).real.mean()/d
    assert abs(leak-cut*s/n)<0.01
    assert abs(np.mean(a**(2*s*d))-0.5)>0.1   # erroneous real-dimension exponent
    print('ball law d',d,'draws',trials,'CDF / conditional leakage OK; doubled exponent excluded')

