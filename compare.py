"""Compare two whole optimization classes using a trial and an upper certificate."""
from pathlib import Path
import sys,json
from flint import ctx,arb
from band import integrate
from majorant import cover,read,require

def compare(profile,atoms,first,second):
    require(type(first) is int and type(second) is int)
    require(0<first<1000 and 0<second<1000 and first!=second)
    cover(atoms)
    trial=integrate(profile,static=first)
    ctx.prec=200
    s=arb(second)/1000
    delta=arb(35)/1000
    beta=arb(18)/100
    estimate=sum(c/(1-t*t*s*s) for t,c in read(atoms))
    E=4*arb('2.6')*delta*(delta/beta).sqrt()/(3*arb.pi())
    upper=(1-delta*s*s)*estimate+E*s*s
    require(trial.is_finite() and upper.is_finite())
    print("trial at",first,"/ 1000",trial.str(16))
    print("upper at",second,"/ 1000",upper.str(16))
    if trial>upper:
        print("strict decrease certified" if first<second else "strict increase certified")
        return True
    print("inconclusive")
    return False

if __name__=="__main__":
    if len(sys.argv)!=5:
        raise SystemExit("usage: python3 compare.py band.json atoms.json 40 140")
    compare(*[json.loads(Path(p).read_text()) for p in sys.argv[1:3]],
            int(sys.argv[3]),int(sys.argv[4]))
