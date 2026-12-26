"""Check the entire complex reflection plane by bilinear interpolation with remainder."""
from flint import arb, acb, ctx
import json
import sys
from functools import lru_cache
from collections import Counter
from pathlib import Path

def require(ok):
    if not ok:
        raise ValueError("certificate failed")

def read(data):
    require(type(data) is list and len(data)>0)
    for p in data:
        require(type(p) is list and len(p)==2 and all(type(k) is int for k in p))
        require(0<=p[0]<1000 and p[1]>0)
    return [(arb(t)/1000,arb(c)/10**12) for t,c in data]

def payoff(x,y):
    # F(x+iy)/y extended to the two axes.
    if x==0:
        return (1+y*y).log()/y if y!=0 else arb(0)
    if y==0:
        return arb.pi()*x.log()/x if x>1 else arb(0)
    z=acb(x,y)
    return (z*z).polylog(2).imag/(2*x)

def cover(data,maxdepth=26):
    require(type(maxdepth) is int and 4<=maxdepth<=26)
    ctx.prec=112
    atoms=read(data)
    total=sum(c for t,c in atoms)
    second=sum(c*t*t/(1-t*t) for t,c in atoms)
    loss=arb(193)/200
    constant=sum(c for t,c in atoms if t==0)
    require(total<arb(83525)/100000 and second<arb(93)/10000)
    require(constant*loss>arb.pi()*arb(1025).log()/64)
    # Special square around the branch point.
    near=sum(c/(1+t*t*arb(290)/256) for t,c in atoms)
    require(near>(arb.pi()/16+(1+arb(16).log()+arb.pi())/15)*16/15)
    print("constant",total.str(14),"quadratic budget",second.str(14))
    counts=Counter()
    pairs=[(sign*t,c/2) for t,c in atoms if t>0 for sign in (1,-1)]
    @lru_cache(maxsize=180000)
    def corner(a,b):
        x,y=arb(a),arb(b)
        D=constant
        for t,c in pairs:
            d=(1-t*x)**2+(t*y)**2
            if not d>0:
                return arb(0),arb(0)
            D+=c/d
        return D,payoff(x,y)
    def visit(a,b,h,level):
        u,v=a+h,b+h
        if a>=15/16 and u<=17/16 and v<=1/16:
            counts["branch"]+=1
            return
        if level>=4 and (a>=.5 or u<=.5):
            scale=loss if u*u+v*v>=12.25 else arb(1)
            corners=[(i,*corner(i,j)) for i in (a,u) for j in (b,v)]
            dist=[(scale*d-p)*(i if a>=.5 else 1) for i,d,p in corners]
            # A failed inequality at a corner inside its required region is fatal.
            for i,d,p in corners:
                require(not d<p)
            if all(m>0 for m in dist) and (u<=.5 or a>=1.0625 or u<=.9375 or b>=.0625):
                if u<=.5:
                    M=arb(8)
                else:
                    l=abs(1-acb(arb(a+h/2,h/2),arb(b+h/2,h/2))**2).abs_lower()
                    L=1+arb(u)**2+arb(v)**2
                    if l>0:
                        Z=L.log().max(-l.log())+arb.pi()
                        M=2/l+Z/(arb(a)**2+arb(b)**2)
                    else:
                        M=None
                if M is not None:
                    for t,c in pairs:
                        r=(1-t*arb(a+h/2,h/2)).abs_lower()**2+(t*b)**2
                        if not r>0:
                            M=None
                            break
                        term=6*t*t/(r*r)
                        if a>=.5:
                            term=term*u+4*abs(t)/(r*r.sqrt())
                        M+=c*term
                    if M is not None and all(m>M*h*h/4 for m in dist):
                        counts[level]+=1
                        return
        if b<.1 and a>=1 and level>=5:
            X=arb(a+h/2,h/2)
            lower=constant+sum(c/((1-t*X).abs_upper()**2+(t*v)**2) for t,c in pairs)
            if loss*lower>arb.pi()/2:
                counts["pole"]+=1
                return
        if level>=maxdepth:
            raise ValueError(("unresolved",a,b,h))
        for i in (a,a+h/2):
            for j in (b,b+h/2):
                visit(i,j,h/2,level+1)
    visit(0.,0.,32.,0)
    print("squares",sum(counts.values()),"depth",max(k for k in counts if type(k) is int))
    return counts

if __name__=="__main__":
    cover(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else "atoms.json").read_text()))
