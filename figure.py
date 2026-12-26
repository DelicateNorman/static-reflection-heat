"""Band shape, integrated transmission and normalized trial conductance."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import spence,roots_legendre
from scipy.optimize import brentq
import json
from pathlib import Path

p=np.array(json.loads(Path("band.json").read_text()))/1.e9
def response(t):
    return sum(a*np.exp(1j*(2*j+1)*t) for j,a in enumerate(p))
def flux(r):
    return r.imag*spence(1-r*r).imag/(2*r.real)
x=brentq(lambda t:t-3*np.tanh(t/2),2,3)
J=lambda t:t**3/(2*np.sinh(t/2))**2
z,w=roots_legendre(180)
t=(z+1)*np.pi/2
r=response(t)
B=w*np.sin(t)*flux(r)
def value(s):
    b=brentq(lambda b:np.dot(w,np.sin(t)*r.imag*b/(1-2*b*np.cos(t)))-s,0,.49,xtol=1.e-16)
    u=1-2*b*np.cos(t)
    return b/s*np.dot(B,J(x*np.sqrt(u))/J(x)/u)
if __name__=='__main__':
    for k in [.001,.04,.07,.5,.999]:
        print("frequency quadrature",k,value(k))
    fig=plt.figure(figsize=(11.8,5.1),facecolor="white")
    ink='#143550'
    teal='#006e66'
    orange='#ba4618'
    fig.text(.055,.91,"A continuous absorption band near the thermal peak",size=19,color=ink,weight='bold')
    fig.text(.055,.84,"The two plates use the same material. Each point of the trial curve uses a rescaled copy of the band on the left.",size=11.5,color=ink)
    a=fig.add_axes([.085,.218,.377,.497])
    b=fig.add_axes([.589,.218,.371,.497])
    for ax in [a,b]:
        for s in ax.spines.values():s.set_visible(False)
        ax.set_facecolor('#f0f4f8')
        ax.tick_params(length=0,labelcolor=ink,pad=5)
        ax.grid(color='white',lw=1.4)
    t0=np.linspace(.00001,np.pi-.00001,1000)
    r0=response(t0)
    a.plot(-2*np.cos(t0),r0.imag,color=teal,lw=2.3,label='Imaginary reflection')
    a.plot(-2*np.cos(t0),flux(r0),color=orange,lw=2.3,label='Channel integral')
    a.set_xlim(-2,2)
    a.set_ylim(0,2.5)
    a.set_xlabel("Rescaled squared frequency   t",color=ink,labelpad=7)
    a.legend(frameon=False,ncol=2,fontsize=9.2,loc='lower center',bbox_to_anchor=(.5,1.01))
    s=np.linspace(.0001,.99999,150)
    b.plot(s,.835246653-.00294*s*s,lw=2.3,color=ink,label="Upper bound")
    b.plot(s,[value(v) for v in s],lw=2.4,color=teal,label="Achievable trial")
    b.set_xlim(0,1)
    b.set_ylim(.79,.84)
    b.set_xlabel("Static reflection   s",color=ink,labelpad=7)
    b.set_ylabel("Normalized conductance",color=ink,labelpad=7)
    b.legend(frameon=False,ncol=2,fontsize=9.4,loc='lower center',bbox_to_anchor=(.5,1.01))
    fig.text(.055,.042,"The optimum lies between the curves. The plot alone gives no comparison of optima at neighboring static values.",size=10.3,color=ink)
    fig.savefig("transfer.png",dpi=165)
