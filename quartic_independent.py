"""Independent checks for the quartic collision certificate.

Use Python 3.11+ and python-flint 0.9.0. This companion checks the
initial mesh, integer capacities, ratio envelopes, and the two central
enclosures using a different series. The full exclusion is obtained by
running the audited GMP code separately.
"""
from fractions import Fraction as Q
from math import factorial,comb
from flint import arb, acb,ctx

if not __debug__:
    raise RuntimeError("Please enable assertions.")
ctx.prec=512


def integer_sizes():
    target=Q("7.4041518200773")
    lower,upper=target-Q("1e-13"),target+Q("1e-13")
    y,rad=Q("3.206091784831850"),Q("1e-14")
    assert 3*lower**2 < 16*(y-rad)**2 < 16*(y+rad)**2 < 3*upper**2
    D=256
    assert 32*(10000*19+40057)*D+320000<2**31
    assert (2*19**2+5**2)*D**2<2**31
    assert 2*19**2*2**16<2**26
    assert (2*300+2)**3<2**31 and 4*1026**2<2**31
    assert 32*19*D<2**31 and 181*38*D<2**31
    assert 4*19**2*D**2<2**31
    assert (2*19**4+32*19**2*5**2+5**4+2*19**2*5**3)*D**5<2**61
    nrow=91*(2*272+3*432+16)
    assert nrow<2**18 and nrow<=8*2048*16
    # Direct worst-case rounding propagation over 16 steps, integer only.
    v=2**20
    s=v
    for j in range(1,17):
        v=(8*v+j-1)//j
        s+=v
    assert s+v<2**36
    assert nrow*s+16*2048*D<2**63
    assert (Q(2*301)*(Q(3,2)*(2**88+2)+2))<2**98
    assert 2*2**98*2**26<=2**125
    assert (2**99+4096)*2**14*2**13<2**127
    assert (2**99+4096)*2**15*2**8<2**127
    assert 2*181**2<=256**2 and (256+107)**2>=2*256**2
    # A relaxed bound for the differentiated majorant factor.
    q=Q(42*41,38*37)
    assert q<Q("1.23")
    assert q*(Q(27,1728)+Q(17,144))<Q(1,4)
    assert Q(91,64)**2>2 and Q(29,100)**2>Q(1,12)
    print("Fixed-width capacities and ratio checks passed.")


def mesh():
    # Integer endpoints in units of 1/8, independent from center code.
    retained=0
    for iu in range(146):
        for iv in range(-152,152):
            v2=(iv*iv,(iv+1)**2)
            if min(v2)-(iu+1)**2<=18*64 and iu*iu-max(v2)<=18*64:
                retained+=1
    assert retained==6642 and retained*192*33==42083712
    # Every subdivision decomposes one box into 16 smaller boxes.
    rows=[(42083712,28278568,0,13795979,9165),
          (146640,8492,0,138141,7),(112,32,1,76,3),(48,0,20,28,0)]
    assert all(q==a+b+c+d for q,a,b,c,d in rows)
    assert all(16*a[-1]==b[0] for a,b in zip(rows,rows[1:]))
    assert sum(Q(a+b+c,16**j) for j,(q,a,b,c,d) in enumerate(rows))==42083712
    assert Q("18.2")**2+18<19**2
    assert Q("18.2")<Q(146,8) and Q("4.02")<Q(33,8)
    # Omega excludes cells only when their complete intervals miss the band.
    print("Mesh",retained,"retained Fourier squares out of",146*304,
          "and",192*33,"temperature squares, weighted coverage exact.")


def direct(a,w):
    # y=x^2/2. The main series in w^2 is avoided entirely.
    # G(a,w) = sum_m gamma(m/2+1/4)/gamma(1/4)
    #                 sum_{j+k=m} a^j (-2)^k w^(2k)/(j! (2k)!).
    assert abs(a)<6 and abs(w)<2
    M=480
    r=arb(3)/4
    gamma=r.gamma()/(arb(1)/4).gamma()
    floor=775177579016860915360574286601913016443101626899814347560083403770629156047606459847123296040310542433519
    assert floor<gamma*2**350<floor+1
    G=[arb(1),gamma]
    for m in range(M):
        G.append((2*m+1)*G[m]/4)
    # The bound for value and both derivatives is (2m+1)^2 G_m 14^m/m!.
    # The two-step ratio is below 1/4 for every m>=M.
    assert Q(2*M+5,2*M+1)**2*Q(98,M+1)<Q(1,4)
    err=2*sum((2*m+1)**2*G[m]*(14**m)/factorial(m) for m in (M,M+1))
    assert err<arb("1e-40")
    Avec=[acb(1)]
    for m in range(1,M):
        Avec.append(Avec[-1]*a/m)
    B=[[acb(1),acb(0),acb(0)]]
    # Recurrence for the Taylor coefficients via the cosine ODE.
    for k in range(1,M):
        prev=B[-1][0]
        B.append([-prev*w*w/(k*(2*k-1)), -2*prev*w/(2*k-1), -2*prev])
    vals=[acb(0)]*3
    for k in range(M):
        c=sum(Avec[m-k]*G[m] for m in range(k,M))
        for i in range(3):
            vals[i]+=c*B[k][i]
    delta=acb(arb("0 +/- 1e-40"),arb("0 +/- 1e-40"))
    return [v+delta for v in vals]


def roots():
    a=acb("2.985194821693937","3.206091784831850")
    F,Fw,H=direct(a,acb(0))
    Y=F*(-a*a/8).exp()
    Yp=(-H/2-a*F/4)*(-a*a/8).exp()
    print("First level",float(abs(Y)),float(abs(Yp)))
    assert abs(Y)<arb("2e-15") and abs(Yp)>1
    target=arb("7.4041518200773")
    assert abs(4*a.imag/arb(3).sqrt()-target)+4*arb("1e-14")/arb(3).sqrt()<arb("1e-13")
    a=acb("3.827447105799947","4.005701315943402")
    w=acb("1.238693559609000","-0.494335105247697")
    F,Fw,H=direct(a,w)
    print("Second level",float(abs(F)),float(abs(Fw)),float(abs(H)))
    assert abs(F)<arb("1.9e-15") and abs(Fw)<arb("1.9e-15") and abs(H)>arb("2.1")
    print("Independent bivariate moment enclosures passed.")


if __name__=="__main__":
    integer_sizes()
    mesh()
    roots()

