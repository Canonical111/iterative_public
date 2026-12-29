"""Second set of sphere inequalities, exploiting the spin-two floors.

Constants use only the rounded hypotheses H in report/sphere.tex.
Every comparison below is rational, with interval bounds on sqrt(2).
"""
from fractions import Fraction as F

def verify_high():
    t=F('1.414213562')
    T=F('1.414213563')
    assert 0<t and t*t<2<T*T
    alpha=F('4.62')
    K=27
    A=570
    H=F('.13')/2
    h0=F('.104')/2
    b=F('.00000305')
    a=1+b
    # Lowest q in the remaining scalar or spin-two primary sectors.
    q0=F('.47')/2-H
    qm=h0-F('.017')/2
    qh=F('.9')/2-H
    q2=F('.268')/2-H
    assert 0<qm and K/(2*F(A))<q2<q0<qh<1-H
    def penalty(q):return A*q*q-K*q
    offset=1-(2-t)*H-alpha
    margins=[offset+penalty(q0),
             offset+t+min(penalty(-qm),penalty(q0)),
             offset+2*t+min(penalty(-qm),penalty(q2)),
             offset+3*t-F(K*K,4*A),
             offset-T+penalty(1-H)]
    assert 2*A*(1-H)-K>T and min(margins)>F('.005')
    lam=F('1.612')
    L=F('1.620')
    assert alpha-3*a-A*(9*b*b+4*b)>lam
    assert alpha-3==L and 3-3*(T+K)+4*A>0
    gamma=(F(3,2)+6*b-F(K,A))*T-F(2,A)
    gmin=(F(3,2)-F(K,A))*t-F(2,A)
    assert 0<gmin<gamma
    # sum s^2 C_phi >= t*h sum s C_phi by positivity.
    neg=4*((F(3,4)+3*H)*T-gmin)
    assert neg<0
    coefficient=gamma**2+8*(F(1,16)-F(3,4)*h0-2*h0**2)+neg*t*h0
    assert coefficient<F('4.16')
    jt=F('.93')
    jmax=F('.943')
    bt=F('.048')
    w=(4*(3-2*T))**2
    assert 3-2*T>0
    assert 2*w/F('1.01')>jt and 2*h0*w/F('1.01')>bt
    assert 2*a*a*(4*(3-2*t))**2<jmax
    # Off the vacuum and T, s >= eta or r >= 4.
    eta=F('.15')
    assert 2*eta<=min(F('.41'),F('.33'))
    gj=F('2.28')
    gp=F('1.82')
    assert gj*(1-a/(2*t)-T*b/eta)>1+jmax/2
    assert gp*(1-2*T*H/F('.41'))>1
    jmass=F('1.94')
    assert 2*a*gj-2*t*jt<jmass
    assert 3*H<F(1,4) and F(5,16)-F(3,2)*H-6*H**2>0
    pmass=F('.0113')
    assert 2*H*(F(5,16)-F(3,4)*H-2*H**2)*gp/(2*t-F(1,2))**2<pmass
    high=F('.192')
    low=F('.081')
    anti=F('1.496')
    assert (1+L/(4*t))**2*jmass*pmass<high**2
    assert (L+4*T)**2*(T*b*gj/eta)*gp<low**2
    assert A*A*2*F('4.16')*b*gj*H*gp<anti**2
    negative=lam+(lam+2*t)*bt
    gap=negative-high-low-anti
    assert gap>F('.05')
    return dict(alpha=alpha,A=A,K=K,s_lower=min(margins),identity=lam,
                stress=(lam+2*t)*bt,high=high,low=low,anti=anti,margin=gap)
