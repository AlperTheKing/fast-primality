"""All-z counts by direct products of local rings, with literal round replays."""
import collections
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT.parent / 'notes/frobenius'))
import sqft3_ref as ref


def local(n, p, c, full):
    # Each entry holds a multiplicity and one representative. For the two
    # smaller moduli, retain every unit satisfying the first round equality.
    groups = {}
    members = []
    u = ref.valuation(n*n-1, 3)
    e = (n*n-1)//3**u
    split = ref.qr_symbol(c,p) == 1
    def insert(z, multiplicity=1, known_fail=False):
        sign = ref.qr_symbol(ref.r_norm(z,p,c),p)
        if sign == 0:
            return
        if not known_fail and ref.r_pow(z,n,p,c) == ref.r_conj(z,p):
            w=ref.r_pow(z,(n*n-1)//8,p,c)
            y=ref.r_pow(z,e,p,c)
            degree=0
            while y != (1,0):
                y=ref.r_pow(y,3,p,c);degree += 1
                assert degree <= u
            key=(sign,w,degree)
            if full:
                members.append((sign,z))
        else:
            key=(sign,None,None)
        if key not in groups:
            groups[key]=[0,z]
        groups[key][0]+=multiplicity

    if full or not split:
        for a in range(p):
            for b in range(p):
                insert((a,b))
    else:
        # In split coordinates (A,B) conjugation swaps entries. A unit obeys
        # z^n=conj(z) exactly when B=A^n and A^(n^2-1)=1. For each sign
        # there are (p-1)^2/2 units, hence subtraction counts all others.
        root=next(i for i in range(p) if (i*i-c)%p==0)
        half=(p+1)//2
        def coords(a,b):
            return ((a+b)*half%p, (a-b)*pow(2*root,-1,p)%p)
        for a in range(1,p):
            if pow(a,n*n-1,p)==1:
                insert(coords(a,pow(a,n,p)))
        for sign in (-1,1):
            survivors=sum(v[0] for k,v in groups.items() if k[0]==sign)
            count=(p-1)**2//2-survivors
            if count:
                z=next(coords(1,b) for b in range(2,p) if ref.qr_symbol(b,p)==sign)
                assert ref.r_pow(z,n,p,c)!=ref.r_conj(z,p)
                insert(z,count,True)
    unit_count=(p-1)**2 if split else p*p-1
    assert sum(v[0] for v in groups.values()) == unit_count
    return groups,members,unit_count


def run(p,q,c,full,out):
    n=p*q
    gp,lp,up=local(n,p,c,full)
    gq,lq,uq=local(n,q,c,full)
    inv=pow(p,-1,q)
    def join(a,b):
        return tuple(x+p*((y-x)*inv%q) for x,y in zip(a,b))
    mr=ref.mr2(n)
    if mr['ok']:
        eps=mr['eps']
    else:
        def root8(groups,l):
            return next(w for sign,w,i in groups if w is not None and ref.r_pow(w,4,l,c)==(l-1,0))
        eps=join(root8(gp,p),root8(gq,q))
    target_p=ref.anchor_set(tuple(x%p for x in eps),p,c)
    target_q=ref.anchor_set(tuple(x%q for x in eps),q,c)
    counts=collections.Counter(); by_code=collections.Counter(); calls=0
    def emit(z,weight,want):
        nonlocal calls
        code,_=ref.sqft3_round(n,c,eps,(1,0),z)
        assert code==want,(n,z,code,want)
        print(n,c,*eps,*z,weight,code,file=out)
        by_code[code]+=weight; calls+=1
    for (sp,wp,ip),(cp,zp) in gp.items():
        for (sq,wq,iq),(cq,zq) in gq.items():
            if sp*sq != -1:
                continue
            if wp is None or wq is None:
                code='conj'
            elif not any(wp==a and wq==b for a,b in zip(target_p,target_q)):
                code='eighth'
            elif ip!=iq:
                code='phi3'
            else:
                code='pass'
            weight=cp*cq
            counts[code]+=weight
            if not full or code=='conj':
                emit(join(zp,zq),weight,code)
    if full:
        for (sp,zp),(sq,zq) in itertools.product(lp,lq):
            if sp*sq != -1:
                continue
            z=join(zp,zq);code,_=ref.sqft3_round(n,c,eps,(1,0),z)
            print(n,c,*eps,*z,1,code,file=out)
            by_code[code]+=1;calls+=1
    eligible=up*uq//2
    assert sum(counts.values())==eligible and counts==by_code
    assert Fraction(counts['pass'],eligible)==ref.exact_round(n,c,{p:1,q:1})['sqft3']
    return {'n':n,'c':c,'eps':eps,'ring_elements':n*n,'norm_zero':n*n-up*uq,
            'norm_plus':eligible,'norm_minus':eligible,'reason_counts':dict(counts),
            'literal_replays':calls,'individual_conjugacy_survivors':full}


if __name__=='__main__':
    rows=[]
    with (OUT/'counts.tsv').open('w') as out:
        for args in [(211,281,-1,True),(229,457,2,True),(211,2969,-1,False),(241,5281,11,False)]:
            rows.append(run(*args,out))
    print(json.dumps(rows,indent=2))
