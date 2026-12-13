"""Exact supplementary inequalities for EXTENDED.md, with no dependencies beyond the local auxiliary file and Python standard library."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")

helper = run_path(str(Path(__file__).resolve().with_name("quadratic.py")))
exp_lower = helper["exp_lower"]
exp_upper = helper["exp_upper"]


def check():
    beta, k, sig, b = Q(5,6), Q(1,16), Q(1,200), Q(1,6)
    z, h = Q('1.033'), Q('1.02')
    e, E = exp_lower(Q(1)), exp_upper(Q(1))
    assert E < Q('2.72')
    assert exp_lower(Q('2.94')) > 18
    assert sig*Q('.49') < Q('.003') and Q('1.003')+sig*6 == z
    for lam in (Q(1),Q(1,2)):
        assert (1+Q(3,4)/lam)*(1-1/exp_lower(Q('1.2')*lam)) > Q('1.12')
    assert Q('1.12')-b/4 > z
    assert exp_lower(Q('1.5')) > 4 and Q('1.2')+b*Q('1.5') == Q('1.45')
    assert sig*(Q('1.45')+Q('.49')) < Q('.012')
    assert exp_upper(Q('.012')) < h
    assert z*beta*E < Q('2.5') and h*sig*b*Q('2.94')**2 < Q(1,7)
    print("Extended state estimates verified")
    def ratio(L):
        return L/(L-k)
    assert z*beta/(1-beta) < Q('5.17')
    assert ratio(Q(1,12)) == 4 and 1+6/e < Q('3.21')
    assert k**2*(Q('3.21')*(b+Q('1.45'))+Q('5.17')) < Q('.041')
    assert ratio(Q(1,12)+1/E) < Q('1.17')
    assert k**2/4*Q('1.17')*(7*2*b+Q('5.17')) < Q('.009')
    assert k**2/4*Q(16,15)*(7*b+6*Q('.49')+1) < Q('.0055')
    assert k-Q('.041') > Q('.021') and k-Q('.0055') == Q('.057')
    print("Square costs and retained dissipation verified")
    assert k*Q('.033')*sig*b/2*max(10*beta,2) < Q('.001')
    assert k*Q('.033')*beta*Q('.02')/(2*Q('.85')) < Q('.001')
    assert k*Q('.033')*beta*sig*b*h/2 < Q('.001')
    assert k*sig*beta < Q('.001')
    assert k/beta == Q('.075') and 2*z < Q('2.075')
    assert z+(1+z)/2 < Q('2.05')
    assert z*sig*Q('2.05') < Q('.011')
    print("Negative log ratio, cost at most 13/1000")
    assert Q(5,3)*(z-1) == Q('.055')
    assert Q('3.5')+beta/e < Q('3.81') and e/(e-1)<Q('1.6')
    assert h*sig*Q('3.81')*(Q(4,3)*Q('1.6')+Q('.055')) < Q('.043')
    assert Q('1.72')+Q(5,3)*Q('.72') == Q('2.92')
    assert h*sig*Q('2.72')*beta*Q('2.92') < Q('.034')
    assert E/2 < Q('1.17')**2
    assert Q('2.92')+Q('3.92')*Q('1.17')*Q('1.25')/2 < Q('5.79')
    assert Q('2.72')+Q('3.92')*Q('1.17')*Q('.8')/2 < Q('4.56')
    assert h*sig*beta*Q('5.79') < Q('.025')
    assert h*sig*Q('4.56') < Q('.024')
    assert h*sig < Q('.006') and h*sig*k*Q(3,2)<Q('.001')
    assert 8*beta*Q('3.4') < 23 and 4*beta < 7
    assert Q(7,2)*(h*sig)**2*36 < Q('.004')
    assert 14*(h*sig)**2*7 < Q('.004')
    assert Q('.043')+Q('.006') == Q('.049')
    assert Q('.024')+Q('.006') == Q('.030')
    assert min(Q('.021')-Q('.013'), Q('.057')-Q('.049'),
               k/2-Q('.030')) > Q(1,1000)
    print("Nonnegative log ratio, retained dissipation at least 1/1000")


if __name__ == "__main__":
    check()
