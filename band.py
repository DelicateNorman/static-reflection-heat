"""One passive band in the dilute limit. Certified by complex ball integration."""
from pathlib import Path
import json,sys
from thermal import peak,weight
from flint import arb, acb, ctx

def require(ok):
    if not ok:
        raise ValueError("invalid band")

def coeffs(data):
    require(type(data) is list and data and all(type(c) is int for c in data))
    p=[arb(c)/10**9 for c in data]
    require(p[0]>1+sum(abs(c) for c in p[1:]))
    require(p[0]>sum((2*j+1)*abs(c) for j,c in enumerate(p) if j))
    return p

def parameters(p,s):
    # Positive derivative on [0,1]. The center frequency is the thermal peak.
    lo,hi=arb(0),arb(1)
    def value(r):
        u=arb(0)
        for c in reversed(p):
            u=u*r*r+c
        return r*u
    for step in range(151):
        mid=(lo+hi)/2
        if value(mid)<s:
            lo=mid
        elif value(mid)>s:
            hi=mid
        else:
            break
    require(value(lo)<s and value(hi)>s)
    r=lo.union(hi)
    beta=r/(1+r*r)
    require(beta>0 and 2*beta<1)
    return beta

def integrate(data,bits=192,static=None):
    ctx.prec=bits
    p=coeffs(data)
    i=acb(0,1)
    pi=arb.pi()
    if static is None:
        factor=1/(pi*p[0])
        cap=arb(2)
    else:
        require(type(static) is int and 0<static<1000)
        s=arb(static)/1000
        beta=parameters(p,s)
        peak_x=peak()
        factor=beta/(pi*s)
        cap=2/(1-2*beta)
    def side(t):
        z=(-i*t).exp()
        m=-z*z
        b=acb(p[-1])
        for c in p[-2::-1]:
            b=b*m+c
        g=z*b
        if not (b.real>0 and abs(g)>1):
            return None,None
        L=b.log()-i*t
        return g,-(-1/(g*g)).polylog(2)-2*L*L
    def kernel(a,analytic):
        g,u=side(a)
        h,v=side(-a)
        if g is None or h is None or (h-g).contains(0):
            return acb("nan")
        base=a.cos()*(g+h)*(u-v)/(2*(h-g))
        if static is None:
            return 2*base
        both=acb(0)
        for k in (1,-1):
            w=1+k*2*beta*a.sin()
            if not w.real>0:
                return acb("nan")
            both+=weight(peak_x*w.sqrt())/w
        return base*both/weight(peak_x)
    delta=arb(2)**(-60)
    ans=acb.integral(kernel,acb(delta),acb(pi/2),abs_tol=arb(2)**(-73),
                     rel_tol=arb(2)**(-73),eval_limit=200000)
    require(ans.imag.contains(0))
    score=factor*ans.real
    err=factor*pi*cap*delta*sum(abs(c) for c in p)
    return score+arb(0,err.abs_upper())

if __name__=="__main__":
    value=integrate(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else "band.json").read_text()))
    print("dilute trial",value.str(20))
    if len(sys.argv)==1:
        require(value>arb("0.8352425527") and value<arb("0.8352425528"))
    for k in ([int(sys.argv[2])] if len(sys.argv)>2 else [1,40,70,500,999]):
        r=integrate(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else "band.json").read_text()),static=k)
        require(r>0 and r<arb('.835246653')-arb('.00294')*(arb(k)/1000)**2)
        if len(sys.argv)==1:
            tests={1:("0.83524251955",40),40:("0.83518945959",140),
                   70:("0.83507973915",240),500:("0.82617604268",None),
                   999:("0.79197395987",None)}
            bound,j=tests[k]
            require(r>arb(bound))
            if j is not None:
                require(arb(bound)>arb(".835246653")-arb(".00294")*(arb(j)/1000)**2)
        print("finite trial",k,"/ 1000",r.str(18))
