import statistics as st, math
from planner import *
from phases import load_phase, PHASES
def cls(c): return 'c=-1' if c==-1 else 'c=2' if c==2 else 'c>=3'
def ms(v): 
    return f"{st.mean(v):.3f}±{(st.pstdev(v) if len(v)>1 else 0):.3f} (n={len(v)})" if v else "-"
for bits in (512,1024,2048,4096):
    recs=load_structure(bits); ph=load_phase(bits); cfg=Cfg()
    print(f"== {bits}")
    G={}
    for rec,p in zip(recs,ph):
        P=make_plan(rec,cfg)
        c=cls(rec['c'])
        u=p['phu']
        G.setdefault(('trial',),[]).append(u['trial'])
        G.setdefault(('setup+choose+final+cleanup',),[]).append(u['setup']+u['choose']+u['final']+u['cleanup'])
        if P.chain in (0,2): G.setdefault(('scalar chain','a=2' if rec['a']==2 else 'a>2'),[]).append(u['chain1'])
        if P.chain==1: G.setdefault(('ring chain',c),[]).append(u['chain1'])
        if P.chain==2: G.setdefault(('torus chain',c),[]).append(u['chain2'])
        if P.fallback:
            G.setdefault(('fallback sqft3',c),[]).append(p['rest'])
            continue
        G.setdefault(('scomp',),[]).append(u['scomp'])
        if P.chain: G.setdefault(('tcomp',),[]).append(u['tcomp'])
        G.setdefault(('tables',),[]).append(u['tables'])
        G.setdefault(('ring round joint' if P.ta else 'ring round scalar-only',c),[]).append(u['ring']/P.R)
        if P.r: G.setdefault(('scalar round',),[]).append(u['scalar']/P.r)
    for k in sorted(G): print(f"   {' '.join(k):38s} {ms(G[k])}")
