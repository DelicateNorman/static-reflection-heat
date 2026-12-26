"""Independent mean value bound with ball gradients and a transformed dilogarithm."""
from flint import acb,arb,ctx
import hashlib,json
from pathlib import Path
from collections import Counter
ctx.prec=166
if hashlib.sha256(Path("atoms.json").read_bytes()).hexdigest()!="cdfc5a8140a5fddbb9bfafd760129356a986e6d94ac6d9457a25388c3d01fd06":
    raise ValueError("This independent check uses the archived atoms only")
atoms=[(arb(t)/1000,arb(c)/10**12) for t,c in json.loads(Path('atoms.json').read_text())]
pi=arb.pi()
count=Counter()

def rem(x,y):
    if y==0:
        return pi*x.log() if x>1 else arb(0)
    if x==0:
        return arb(0)
    z=acb(x,y)
    if abs(z)>1:
        return abs(z).log()*(pi-2*z.arg())-(1/z**2).polylog(2).imag/2
    return (z*z).polylog(2).imag/2

def test(a,b,h):
    x,y=arb(a+h),arb(b+h)
    X,Y=arb(a+h,h),arb(b+h,h)
    r2=X*X+Y*Y
    scale=arb(1) if r2<arb('12.25') else arb(193)/200
    if a>=15/16 and a+2*h<=17/16 and b+2*h<=1/16:
        count['branch']+=1
        return True
    if b<.25 and a>=1.375:
        lo=atoms[0][1]
        for t,v in atoms[1:]:
            lo+=v/2/((1-t*X).abs_upper()**2+(t*Y).abs_upper()**2)
        if scale*lo>pi/2:
            count['pole']+=1
            return True
    if a<1/1024:
        if a+2*h>1/1024:
            return False
        # axis with Taylor error in x. D >= sum c/(1+t^2 R^2).
        D=sum(c/(1+t*t*r2) for t,c in atoms)
        if b<.0625:
            ok=scale*D>Y.abs_upper()+arb('2e-6')
        else:
            R=(1+Y**2).log()/Y
            ok=scale*D>R+arb('2e-6')
        if ok:count['axis']+=1
        return ok
    if r2<arb('.16'):
        count['origin']+=1
        return True
    Z=acb(X,Y)
    if a>=1:
        L=(Z*Z-1).log()-acb(0,pi)
    else:
        L=(1-Z*Z).log()
    w=L/Z
    if not w.is_finite():
        return False
    val=x*atoms[0][1]
    dx=atoms[0][1]
    dy=arb(0)
    for t,c in atoms[1:]:
        U=1+t*t*(x*x+y*y)
        val+=x*c*U/(U**2-4*t*t*x*x)
        for k in (t,-t):
            W=1-k*X
            Q=W**2+(k*Y)**2
            if not Q>0:
                return False
            v=c/(Q*Q)
            dx+=v*(Q/2+k*X*W)
            dy-=v*(k*k*X*Y)
    dx=scale*dx+w.imag
    dy=scale*dy+w.real
    ok=scale*val-rem(x,y)>h*(dx.abs_upper()+dy.abs_upper())
    if ok:count['gradient']+=1
    return ok

def verify(a,b,h):
    if h<=.5 and test(a,b,h):
        return
    if h<2.**-23:
        raise RuntimeError((a,b,h))
    for i in (a,a+h):
        for j in (b,b+h):
            verify(i,j,h/2)
if __name__=='__main__':
    for i in range(0,32,4):
        verify(i,0,2.)
        for j in range(4,32,4):
            verify(i,j,2.)
        print(i,count,flush=True)
