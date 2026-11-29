import costmodel as cm, fitdiag, sys
alts = {"B unweighted": (("jac","inv","sm_2","sm_x"), False),
        "B weighted": (("jac","inv","sm_2","sm_x"), True)}
for bits in (512,1024,2048,4096):
    for name, (fixed, w) in alts.items():
        par = cm.fit_bits(bits, fixed, w)
        c = par["coef"]
        print(f"== {bits} {name}: " + " ".join(f"{k}={c[k]*bits:.3f}" for k in cm.REG))
        if len(sys.argv) > 1:
            for suffix, mult in (("",1.0),("_Bx4",4.0),("_Bq4",0.25)):
                out = fitdiag.diag(bits, c, suffix, mult, verbose=False)
                print(f"     {suffix or 'default':8s} " + " | ".join(f"{k.replace('chain1:','ch:').replace('scalar-only','s')} {v[2]/v[1]-1:+.1%}/{v[3]:.3f}" for k, v in out.items() if v[0] >= 3))
