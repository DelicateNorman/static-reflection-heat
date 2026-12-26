"""Flux, symmetry, static moment and malformed-certificate checks."""
import json
from pathlib import Path
from flint import acb,arb,ctx
from majorant import payoff,cover,read,require
from band import coeffs,integrate

def channel(x,y):
    # The original wavevector integral, finite part plus analytic tail.
    def fun(q,analytic):
        a=(-2*q).exp()
        return 4*q*y*y*a/((1-(x*x-y*y)*a)**2+4*x*x*y*y*a*a)
    a=arb(0)
    for lo,hi in zip([0,1,4,12],[1,4,12,62]):
        u=acb.integral(fun,acb(lo),acb(hi))
        require(u.imag.contains(0))
        a+=u.real
    require((x*x+y*y)*arb(-124).exp()<arb(1)/2)
    tail=16*y*y*arb(-124).exp()*(arb(62)/2+arb(1)/4)
    return a+arb(0,tail.abs_upper())

def compare():
    ctx.prec=182
    for a,b in [(0,0.5),(0,2),(0.5,1),(1,0.125),(1.75,.03125),
                (2,1),(2,2),(3,3),(5,.125),(15,2)]:
        x,y=arb(a),arb(b)
        v=channel(x,y)
        w=y*payoff(x,y)
        require(w.overlaps(v) and abs(w-v)<arb('1e-38'))
    print('10 independent channel integrals matched')
    # Two discrete atoms and the rational change r -> r/(1-tr).
    for t in [arb(k)/10 for k in (-6,0,6)]:
        # r=1/(4-u)+2/(7-u)=(15-3u)/((4-u)(7-u))
        h=11-3*t
        d=28-15*t
        g=(h*h-4*d).sqrt()
        a,b=(h-g)/2,(h+g)/2
        p,q=(15-3*a)/g,(3*b-15)/g
        require(p>0 and q>0 and a>0)
        require(abs(p/a+q/b-15/d)<arb("1e-45"))
    print("static residues matched for three transformed responses")

def negative():
    p=json.loads(Path("band.json").read_text())
    q=json.loads(Path("atoms.json").read_text())
    count=0
    cases=[(coeffs,c) for c in [[],[True],[1000000000],[2100000000,800000000],p+[1.5]]]
    cases+=[(read,c) for c in [[],[[1000,1]],[[-1,1]],[[0,0]],[[True,9]],[[1,2,3]]]]
    cases+=[(cover,q+[[0,5000000]]),(cover,q[1:]),(lambda v:cover(v,6),q),
            (cover,[[0,800000000000]]),(cover,[[0,834000000000]])]
    for func,data in cases:
        try:
            func(data)
        except ValueError:
            count+=1
        else:
            raise AssertionError("bad certificate passed")
    print(count,"invalid or insufficient certificates rejected")
    # The last two constant-only majorants fail at real responses near e.
    require(arb.pi()/arb(1).exp()>arb('.834'))

if __name__=="__main__":
    compare()
    negative()
