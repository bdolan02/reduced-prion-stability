"""Floating point falsification tests for the arguments in ALL.md and LINEAR.md.
Only standard-library Python is required. These experiments cannot prove a sign.
"""
from math import exp, log, expm1, log1p, cos, pi, ceil, fsum, isfinite
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def rule(n):
    result = []
    for j in range(n):
        x=cos(pi*(j+.75)/(n+.5))
        for _ in range(12):
            t,p=1.,x
            for k in range(2,n+1):
                t,p=p,((2*k-1)*x*p-(k-1)*t)/k
            slope=n*(t-x*p)/(1-x*x)
            x1=x-p/slope
            if abs(x-x1)<1.e-15:
                break
            x=x1
        result.append((x,2/((1-x*x)*slope*slope)))
    assert abs(fsum(x[1] for x in result)-2)<1.e-12
    return result


nodes=rule(16)


def integral(f,lo,hi):
    if lo==hi:
        return 0.
    n=max(1,ceil(abs(hi-lo)/5))
    width=(hi-lo)/(2*n)
    return width*fsum(weight*f(lo+(2*i+1+x)*width)
                       for i in range(n) for x,weight in nodes)


class Model:
    def __init__(self,a,l,p,beta,scale=1,linear=False):
        self.a=a
        self.l=l
        self.b=a/l
        self.linear=linear
        self.eta=(5+3*l)/8 if linear else l
        self.c=scale*l*(1 if linear else l)/200
        self.g=self.b*self.c
        self.p=p
        self.o=1-p
        self.beta=beta
        self.alpha=1-beta
        self.m=1-a

    def graph(self,v):
        # Bisection for 1 - lambda C = yhat.
        low=-self.beta
        high=min(0.1, .9/self.l)
        for _ in range(64):
            C=(low+high)/2
            f=C-self.beta*expm1(self.p*log1p(-self.l*C)+self.o*v)
            if f>0: high=C
            else: low=C
        C=(low+high)/2
        ds=self.beta*exp(self.o*v+self.p*log1p(-self.l*C))
        R=self.l*ds/(1-self.l*C)
        cv=self.o*ds/(1+self.p*R)
        cvv=self.o*cv*(1-self.p*R**2)/(1+self.p*R)**2
        return C,ds,cv,cvv

    def pieces(self,v):
        C,ds,cv,cvv=self.graph(v)
        d0=self.beta*exp(self.o*v)
        D0=self.alpha+d0
        def values(s):
            y=exp(s)
            d=self.beta*exp(self.o*v+self.p*s)
            D=self.alpha+d
            q=expm1(self.g*(s-v))/self.b
            G=expm1(s)+self.l*C
            t=expm1(self.p*s)/self.p if self.p else s
            av=self.l/2*self.o*d0*t
            A=self.l/2*(self.alpha*s+d0*t)
            B=G+A
            N=self.m*cv-self.b*av
            Nv=self.m*cvv-self.b*self.o*av
            F=D*(G-self.a*B/2+self.l*(d-ds)/2+N*q)
            K=(self.o*d*(y-1+self.l*(D-.5+C/2))-N*y
               +(self.o*d*N+D*Nv)*q-D*N*self.c*exp(self.g*(s-v)))
            return d,D,q,G,av,A,B,N,F,K
        return C,ds,cv,D0,values

    def sign(self,x,u,v):
        C,ds,cv,D0,values=self.pieces(v)
        d,D,q,G,av,A,B,N,F,K=values(u)
        r=1+C-x-self.b*B
        delta=d-ds
        L=self.l*D0*u*expm1(u)
        T=self.l*D0*C*v
        main=self.l*r*r/(2*self.b)
        cost=q*integral(lambda t:values(t)[-1],v,u)
        drift=fsum([main,(1-self.a/2)*G**2,self.m*G*A,-self.a*A*A/2,
                    -self.m*self.l*self.eta/2*D0*C*q/self.c,
                    delta*G/self.b,self.l*delta**2/(2*self.b),
                    self.m*cv*(d-self.beta*exp(v))*q/self.b,-av*delta*q,-cost])
        bound=main+.8*G**2+(.05*L+.02*T if self.linear else .06*L+.17*self.l*T)
        return drift,bound,drift-main,bound-main

    def energy(self,x,u,v):
        # Direct quadrature of the defining potential, not of the drift.
        def diagonal(t):
            C,ds,cv,D0,values=self.pieces(t)
            d,D,q,G,av,A,B,N,F,K=values(t)
            return F+N*B+self.m*cv*(d-ds)/self.b+self.m*self.l*self.eta/2*D0*C/self.c
        C,ds,cv,D0,values=self.pieces(v)
        B=values(u)[6]
        r=1+C-x-self.b*B
        return r*r/(2*self.b)+integral(lambda t:values(t)[8],v,u)+integral(diagonal,0,v)

    def numeric(self,x,u,v):
        d,D,q,G,av,A,B,N,F,K=self.pieces(v)[-1](u)
        xp=self.b*(1+self.l-self.l*x-exp(u)*x/D)
        up=x/D-1
        vp=self.b*q
        h=1.e-3/max(1.,abs(up),abs(xp),abs(vp))
        def val(k):
            return self.energy(x+k*h*xp,u+k*h*up,v+k*h*vp)
        return -(val(-2)-8*val(-1)+8*val(1)-val(2))/(12*h*self.b)


def main(linear):
    print('LINEAR' if linear else 'ALL')
    rng=Random(140614 if linear else 140613)
    print("Pointwise tests at the earlier obstruction states")
    for n in (600,1000,100000):
        model=Model(1/n,1,0,.5,linear=linear)
        for name,x,y,z in (('A',1-20/n,1.,1.),('B',.75,1.,.25)):
            drift,bound,*_=model.sign(x,log(y),log(z))
            assert drift>=bound>0
            print(name,n,"-E'/b %.8g, lower %.8g"%(drift,bound))
    # Finite differences use a moderate range to control cancellation.
    for i in range(128):
        a=rng.uniform(.04,1/14)
        l=rng.uniform(.4,1.)
        p=rng.choice([0.,rng.uniform(0,.999)])
        beta=rng.uniform(.05,.99)
        model=Model(a,l,p,beta,linear=linear)
        x,u,v=rng.uniform(.3,1.1),rng.uniform(-2,1),rng.uniform(-2,.02)
        drift=model.sign(x,u,v)[0]
        diff=model.numeric(x,u,v)
        assert abs(drift-diff)<1.e-5*max(abs(drift),1.),(drift,diff,i)
    print("Potential differentiated numerically at 128 points, tolerance 1e-5 max(1,|drift|)")
    stress=0
    for i in range(12000):
        l=rng.choice([1.,.5,.01,.00001,rng.random()])
        a=rng.choice([1/14,1.e-4,1.e-8,10**rng.uniform(-7,-1.15)])
        p=rng.choice([0.,.00001,.5,.99,.9999999,rng.random()])
        beta=rng.choice([1.e-7,.5,.999,.9999999,rng.random()])
        model=Model(a,l,p,beta,rng.choice([1.,.0001]),linear)
        v=rng.uniform(max(-.5/a,-25),.025)
        u=rng.uniform(max(-.5/a,-25),min(log(2/a),8))
        d,D,q,G,av,A,B,N,F,K=model.pieces(v)[-1](u)
        if l*D>2.1: continue
        x=1+model.graph(v)[0]-model.b*B
        # Set r=0 algebraically to expose the scalar test even for x<=0.
        drift,bound,scalar,target=model.sign(x,u,v)
        assert isfinite(drift) and scalar>=target-1e-11,(i,scalar,target)
        stress+=1
    print('Admissible scalar stress comparisons',stress)
    print('Floating point probes only. No claims about reachability or a universal sign.')


if __name__=='__main__':
    main(False)
    main(True)

