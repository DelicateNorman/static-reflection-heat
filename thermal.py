"""Inequalities for the logarithmic thermal profile and the final comparison."""
from flint import arb,ctx
from majorant import require,read
from pathlib import Path
import json

def peak():
    a,b=arb(2),arb(3)
    for k in range(146):
        x=(a+b)/2
        if x>3*(x/2).tanh():
            b=x
        else:
            require(x<3*(x/2).tanh())
            a=x
    return a.union(b)

def weight(x):
    return x**3/(2*(x/2).sinh())**2

def proof():
    ctx.prec=210
    p=peak()
    print('thermal peak',p.str(23),weight(p).str(23))
    D=arb(46)/100
    def curvature(x):
        a=x/2
        return x/4*(1/a.tanh()-a/a.sinh()**2)
    K=sum((1-arb(2*i-1)/8)*curvature(p*(-D*i/8).exp())/4 for i in range(1,5))
    delta=arb(35)/1000
    beta=arb(18)/100
    require(1-(-D*D*K).exp()>D*D*beta and D*D*beta>delta)
    require(arb('13.25').log()<arb('2.6'))
    print("curvature integral",K.str(18))
    c=read(json.loads(Path("atoms.json").read_text()))
    a=sum(v for t,v in c)
    b=sum(v*t*t/(1-t*t) for t,v in c)
    loss=delta*a-b-4*arb('2.6')*delta*(delta/beta).sqrt()/(3*arb.pi())
    print("net quadratic decrease from upper intercept",loss.str(18))
    require(loss>arb('.00294') and a<arb('.835246653') and b<arb('.0093'))
    require(a-loss*arb('.04')**2<arb('.8352425527'))
    return p

if __name__=="__main__":
    proof()
    a=arb('0.835246653')
    low=arb('0.8352425527')
    budget=arb('.07')
    eps=a-low
    require(eps<arb('.00000411'))
    require(arb('.0093')+eps/arb('.3')**2 < arb('.0095'))
    require(arb('.00294')-eps/budget**2>arb('.002'))
    missing=(eps+arb('.0113')*budget**2)/arb('.035')
    rest=low-arb('.002')*budget**2-missing
    require(rest>arb('.833'))
    penalty=arb('.035')*arb('.833')-4*arb('2.6')*arb('.035')*(arb('.035')/arb('.18')).sqrt()/(3*arb.pi())
    require(penalty>arb('.012'))
    print("mass retained above",rest.str(12),"thermal loss coefficient above",penalty.str(12))
    def derivative(u):
        return -arb(-u).polylog(2)-2*(1+u).log()
    a,b=arb(20),arb(21)
    require(derivative(a)<0 and derivative(b)>0)
    for _ in range(120):
        m=(a+b)/2
        if derivative(m)<0:
            a=m
        else:
            require(derivative(m)>0)
            b=m
    u=a.union(b)
    L=-(-u).polylog(2)/(2*u.sqrt())
    require(arb('.6800732594')<L<arb('.6800732595'))
    print("single Lorentzian maximum",L.str(18))
