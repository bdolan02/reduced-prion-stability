"""Rational joins, projection domains and inequalities used between covers."""
from fractions import Fraction as F
from pathlib import Path
import re

here=Path(__file__).resolve().parent


def table(name,size):
    rows=[]
    for line in (here/name).read_text().splitlines():
        xs=line.split()
        assert len(xs)==size
        assert all(re.fullmatch(r'-?(?:[1-9][0-9]*|0)',v) for v in xs)
        row=[F(int(v),10**9) for v in xs]
        assert max(map(abs,row))<=100
        rows.append(row)
    assert len(rows)==245
    return rows


def border(q):
    a=q-41
    return -F('2.68')-a*(F('.032')+a*F('.00046'))


def mid(q):
    a=(q-60)/32
    return -F('5.028')-a*(F('1.163')+a*(F('.057')+a*F('.078')))


def top(t):
    return F('.734')+t*(-F('.588')+t*(-F('1.035')+t*F('.797')))


def sides(c,l,b):
    r=abs(l)+abs(b)
    return c-r,c+r


def all_points():
    lo=F(265,8)
    hi=F(2727,32)
    assert (lo-60)/32>-1 and (hi-60)/32<1
    assert F('1.163')-2*F('.057')>0
    assert F('.032')+2*F('.00046')*(lo-41)>0
    assert -6<border(hi)<border(lo)<-2
    assert F('.588')+2*F('1.035')+3*F('.797')<6
    assert max(top(F(i,64)) for i in range(-64,65))+F(6,128)<F('.86')
    assert F('.86')+F('.42')<F('1.25')**2
    print('PASS entrance radius, monotonic center and outer domain')


def interior():
    rows=table('rows.txt',24)
    strips=table('strips.txt',9)
    prev=F(133,4)
    margins=[]
    bounds=[]
    for row,strip in zip(rows,strips):
        ql,qh,A,xA,yA,YA,cA,dA,kA,gA,ha,va,S,xS,yS,YS,cS,dS,kS,gS,hs,vs,E,ve=row
        a,da,b,db,r,w0,we,wm,ps=strip
        assert ql==prev<qh
        prev=qh
        aa,ab=sides(a,da,0)
        ba,bb=sides(b,db,0)
        al,au=sides(A,xA,yA)
        sl,su=sides(S,xS,yS)
        assert min(aa,ba,ha,va,hs,vs,w0,we,wm,ps,ve)>0
        assert -7<al-ha<au+ha<sl-hs<su+hs<0
        assert 0<r<hs<E
        assert su+E<border(qh)+F('.05')<0
        assert sl-E>au-ha*F('.33')
        length=sl-au+ha*F('.33')-r
        assert length>0
        bottom=min(mid(qh)-F('1.25'),al-ha*F('.33'))
        assert -8<bottom<su
        assert 1+bb*(bottom-su)>F('.15')
        bounds.append(1+bb*(bottom-su))
        # S exit implies d in [0,D] on the negative side.
        D=(E-r)/length
        assert 0<D<1
        w=min(w0,w0+D*(we-w0+(1-D)*wm))
        assert 1-bb*E>0
        key=w-ve-ab*E**2/(1-bb*E)
        assert key>0,(ql,key)
        margins.append(key)
    assert prev==F(2717,32)
    assert min(margins)>F(1,10**6)
    print('PASS 245 middle rows without gaps')
    print('PASS common denominator > 3/20 and both exit margins > 1/1000000')


def seams():
    ql=F(67897,2048)
    qh=F(10907,128)
    assert ql<F(133,4)<F(2717,32)<qh
    assert F('.0003')<4*ql/25-F('5.304101705')<4*F(133,4)/25-F('5.304101705')<F('.016')
    assert F('.001')<F('13.634851848')-4*qh/25<F('13.634851848')-4*F(2717,32)/25<F('.05')
    b=F('.385')
    for q,S,a,c in [(F(133,4),-F('4.044335326'),F('.143'),F('.055')),
                     (qh,-F('6.015575206'),F('.283'),F('.111'))]:
        assert S+F('.2')<border(q)+F('.05')<0
        assert 1+b*(mid(q)-F('1.25')-S)>F('.15')
        end=F('.2')
        error=abs(c-a*b)*end**3+a*b*b*end**4
        assert error+F('.00022')<F('.00044')
        assert F('.178')<F('.18')<F('.191')<F('.197')<end
    print('PASS both end rows, exponent conversion and both exit comparisons')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    all_points()
    interior()
    seams()
