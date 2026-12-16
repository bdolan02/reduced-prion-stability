"""Exact arithmetic for WINDOWS.md. These are implications of the attested
interval comparisons. The C++ runs provide the premises, not this script."""
from fractions import Fraction as Q
from math import ceil
import sys
if not __debug__:raise ValueError("enable Python checks")
f=Q
def verify():
    # Each projected state lies in the section lemma.
    c=f('1.7')
    assert f('.04671')+c*f('.003956')<f('.054')
    assert c*(f('.0005')+f('1e-9'))+f('1e-9')<f('.000851')
    assert 2*(f('.000341')+f('.000851'))<=f('.002384')
    assert f('.59')<1-f('.403')*f('1.009')
    assert 1-f('.403')*f('.989')<f('.602')
    # Separation on outer panels, then on either transition arc
    assert 2*f('.0022')*7500/128/f('.602')>f('.4')
    assert f('.4')>810*f('1e-6')+f('1.4')*f('.27')
    assert max(1489-652,1588-1488+653)<f('.54')*1587
    for slope,width in [(f('.35'),6002),(3,f('355.18'))]:
        a=f(7500)*slope/128**2/f('.602')
        assert a*width>810 and a*2*1587>840
    print('PASS B0 >= 810 d^2 + 1.4 d r. Transition arcs allow 840 d r.')
    for tag,low,high,pv,vu,vv,ratio,lo,hi in [
          ('small','1.69974','1.70838','2.796','.003956','.04671','.0025','1.692','1.716'),
          ('full','1.67','1.734','2.88','.027','.084','.018','1.61','1.79'),
          ('narrow','1.703','1.705','2.80','.0004','.045','.00025','1.702','1.706')]:
        a,b,p,q,r,s,l,h=map(f,(low,high,pv,vu,vv,ratio,lo,hi))
        assert a-p*s>l and b+p*s<h and q+r*s<l*s
        print('PASS',tag,'cone ratio',ratio,'factors',lo,hi)
    m,M=f('1.692'),f('1.716')
    lo,hi=f('1.61'),f('1.79')
    R=f('.00425')
    assert f('.002384')*M<R
    assert R+f('.000851')<f('.006')
    assert f('1e-9')+f('.054')*f('.000501')+R*f('.0025')<f('.0005')
    assert R*M*hi**2<f('.024')
    assert f('.024')+f('.000851')<f('.032')
    assert f('.0005')+f('.018')*f('.024')<f('.0012')
    # Absolute clock drift by any of the indicated marks.
    vu=f('1.33')+f('.61')*f('.018')
    cc=(f('1.33')*c+f('.61'))*f('.000501')/(1-f('.054'))
    assert 128*(f('.000103')+cc+vu*f('.024')/(lo-1))<8
    # Lower bound on the difference T_left-T_right, including the confined marks.
    a=f('1.15')-f('.61')*f('.018')
    defect=f('.000206')+(f('1.33')*c-f('.44'))*f('.001')/(1-f('.054'))
    assert a>f('1.13') and defect<f('.00214')
    assert f('1.13')*f('.00260')*(1/M+1/M**2)>f('.00214')
    # For k>=2 and B_k>=.00260 the short pulse is strictly above log(1.01).
    def signal(y,ratio,b,k):
        return (y-3*ratio)*b-(5*c+3)*f('.001')*f('.054')**k
    assert signal(f('4.13'),f('.018'),f('.00260'),2)>f('.01')
    assert signal(f('1.75'),f('.018'),R*lo,3)>f('.01')
    assert f('1584')+16<1616 and 1476+16<1508
    assert 1579<128*f('12.34')<128*f('12.46')<1595
    assert 1595-1024<600 and 2048-1579<600
    # Extra bands of spacings for which the two windows cover every offset.
    for k,b,e in [(1,995,1089),(2,600,726)]:
        # k periods of the grid removed. The displacement modulo the
        # sampling step and its complement are both <600.
        assert 1579>k*e and 1595<(k+1)*b
        assert 1595-k*b<=600 and (k+1)*e-1579<=600
    print('PASS drift < 8, two visible 600-unit windows, pulse and grid inequalities')
    # Two longer mean-clock windows and one earlier interval.
    H=f('.038')
    assert f('.002384')*hi**4<H and R*lo**5>H
    assert hi*H<f('.0681') and H/hi>f('.0212') and H/hi**2>R
    assert H+f('.000851')<f('.040') and f('.0005')+H*f('.018')<f('.0012')
    assert f('1e-9')+f('.000501')*c*f('.054')**4<f('1e-7')
    assert f('1e-7')+f('.0686')*f('.018')<f('.0013')
    assert f('1e-7')+f('.0686')<f('.069')
    assert f('.0212')*f('1.13')*sum(1/hi**j for j in range(1,5))-f('.00214')>f('.0212')
    assert f('.000206')+(f('1.33')*c-f('.44'))*f('.001')/(1-f('.054'))<f('.00214')
    assert vu/(lo-1)+f('.00214')/f('.0212')<f('2.31')
    assert vu/(lo-1)+f('.00214')/H<f('2.26')
    assert 128*(f('.000103')+cc+vu*f('.0681')/(lo-1))<21
    # Adjacent mean-clock periods. One can sum the two absolute deviations
    # before dividing by two, using the sum B instead of two separate maxima.
    assert 128*(vu*H/2+(f('1.33')*c+f('.61'))*f('.000501'))<f('3.7')
    assert f('1587.244')-f('3.7')>1583 and f('1587.245')+f('3.7')<1591
    assert H/lo<f('.024') and H/hi**2>R
    assert f('1.13')*H/hi**3>f('.00214')
    assert signal(f('1.75'),f('.018'),H/hi**2,3)>f('.01')
    # Relative to the beginning of the earlier long interval,
    # translated residues start at 0, D1-18-Delta and 2Delta+100-D0.
    assert 1591-18-797<=777 and 1583-18-1280>0
    assert 1583+779>=2*1181
    assert 2*1181+100-1591>0
    assert 3*1280+100-1583<=1583+779 and 1181+684>=1591
    print('PASS all real sampling spacings through 1280 provided the two sample.cpp windows hold')
    # Sharp terminal comparison for the four decades.
    assert 7500*f('.35')*19986/128**2/f('.602')>4500
    assert 7500*3*f('1999.9')/128**2/f('.602')>4500
    assert 6002*f('64')*f('.3802')/128/f('.602')>1890
    assert f('.0026')/m**5 +f('.000014')<f('.0003')
    assert f('.000008')+f('.000000002')+f('.0025')*f('.0003')<f('.00002')
    assert (f('1.15')-f('.61')*f('.0025'))*(1-1/M**26)/(M-1)>f('1.60')
    assert f('.000206')+(f('1.33')*c-f('.44'))*f('.000016')/(1-f('.054'))<f('.00024')
    assert signal(f('4.13'),f('.0025'),f('.00130'),26)+f('2.54')*(f('1.60')*f('.00130')-f('.00024'))>f('.01')
    # Narrow second arc. Orientation and derivative cone.
    assert f('2000.1')*70*f('3.3')/128/f('.59')<6200
    assert f('3.45')*64/128>f('1.7')
    assert (f('.027')+f('.084')*f('.322'))/f('1.67')<f('.033')
    assert f('1.67')-f('2.88')*f('.033')>f('1.57')
    assert (f('.027')+f('.084')*f('.033'))/f('1.57')<f('.019')
    assert f('1.67')-f('2.88')*f('.019')>lo
    assert (f('.027')+f('.084')*f('.019'))/lo<f('.018')
    assert f('1.15')-f('.61')*f('.322')>f('.95')
    print('PASS expanded arcs, fast pulse at the first, monotonicity signs at the second')
    print('decade N step<=56 step<=600 step=1024 step<=1280 K time-slab')
    for n,k,time in [(6,27,44200),(7,35,57044),(8,44,71241),(9,53,85453)]:
        d=f(1,10**n)
        assert f('.4')*d*m**(k-3)>f('.0026')
        assert 4500*d**2*m**(k-1)>f('.0026')
        assert 1890*d**2*f('1.702')**(k-6)*m**5>f('.00130')
        assert 6200*d**2*M**(k-4)<f('.003')
        assert 6200*d**2*M**(k-4)*hi**4<f('.020')
        assert f('1.7')*d*f('1.67')*f('1.57')*lo**(k-3)*f('.95')>f('1.001')/128
        P=f('1587.245')
        # Contact at the indicated edge will be tested on this two-unit slab.
        L,H=time-1,time+1
        assert 984<L-((k+1)*P-1488+8)
        assert 1584>H-((k+1)*f('1587.244')-1489-8)
        assert k*P-635+8+1420<L and (k-2)*P+8+1420<L
        assert f(205,512)*1587>635
        N=0
        while 810*d*d*m**N<R:N+=1
        print(n,N,ceil((N+1)*P+8+1476),ceil((N+2)*P+8+1584),
              ceil((N+3)*P+8+1584),ceil((N+6)*P+1700),k,'['+str(L)+', '+str(H)+']')
    print('PASS all four late-phase reductions. The eight edge times are separate integration checks.')
if __name__=='__main__':verify()
