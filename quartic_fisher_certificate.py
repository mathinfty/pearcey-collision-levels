"""Rational certificate for the first zero of the quartic scaling integral.

Run with Python 3 and assertions enabled. All computations are rational.
"""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Please enable assertions.")


def gamma_quarter(m):
    # Integrate through u=4. The next term bounds the alternating tail.
    term=Q(1)
    total=Q(0)
    for j in range(1351):
        total += term/(4*j+m+1)
        term *= -Q(256,j+1)
    total *= 4**(m+1)
    err=abs(term)*4**(m+1)/(m+1)+Q(100,271)**256/4
    return total-err,total+err


d0,d1=gamma_quarter(0)
n0,n1=gamma_quarter(2)
r=Q(3379891200336423644977,10**22)
assert 0<d0 and 0<n0 and r<n0/d1<n1/d0<r+Q(1,10**22)
assert Q(1,4)<r<Q(1,2)
assert sum(Q(1,factorial(k)) for k in range(8)) > Q(271,100)
slope=775177579016860915360574286601913016443101626899814347560083403770629156047606459847123296040310542433519
assert slope < 2**350*n0/d1 < 2**350*n1/d0 < slope+1
from pathlib import Path
assert ('slope="'+str(slope)+'"') in Path(__file__).with_name('quartic_exact.cpp').read_text(encoding='utf8')
print("Dyadic gamma ratio checked at 350 bits.")


def coeffs(s,n):
    d=[Q(1),s]
    for j in range(n):
        d.append(d[j]*(2*j+1)/(4*(j+1)*(j+2)))
    return d


# Global majorant and the two tails used in quartic_exact.cpp.
d=coeffs(Q(1,2),1024)
assert sum((j+1)*d[j]*17**j for j in range(1024)) < 2**112
assert 2*sum(j*d[j]*17**j for j in (1024,1025)) < Q(1,2**512)
assert 17**1024 < 2**4190
assert Q(17**2*(2*1024+1),4*1024*1025)<Q(15,100)

# Coefficients of Y''=a^2 Y/16, with approximate slope r at zero.
c = [Q(1), r, Q(0), Q(0)]
for j in range(4, 84):
    c.append(c[j-4]/(16*j*(j-1)))
assert sum(c[j]*5**j for j in range(80)) < 15
assert sum(j*c[j]*5**(j-1) for j in range(1,80)) < 17
assert 2*sum(c[j]*5**j for j in range(80,84)) < Q(1, 10**26)
assert 2*sum(j*c[j]*5**(j-1) for j in range(80,84)) < Q(1, 10**26)
assert Q(625, 16*80*79) < Q(1,100)
assert Q(625, 16*79*76) < Q(1,100)

x = Q(2985194821693937, 10**15)
y = Q(3206091784831850, 10**15)
assert x*x+y*y < Q(9,2)**2


def norm_square(coeffs):
    a = b = Q(0)
    for u in reversed(coeffs):
        a, b = a*x-b*y+u, a*y+b*x
    return a*a+b*b


assert norm_square(c[:80]) < Q(1,10**30)
assert norm_square([j*c[j] for j in range(1,80)]) > Q(6,5)**2
# The slope and truncation errors for value and derivative are both <10^-19.
assert 4*Q(18,10**22) + Q(1,10**26) < Q(1,10**19)
# The ODE bounds |Y''| by 25 on |a|<=5.
radius = Q(1, 10**14)
assert Q(2,10**15) + 25*radius**2 < radius
L=Q('7.4041518200773')-Q(1,10**13)
U=Q('7.4041518200773')+Q(1,10**13)
assert 3*L**2<16*(y-radius)**2<16*(y+radius)**2<3*U**2
print("The open disk of radius 1e-14 about")
print("  2.985194821693937 + 3.206091784831850 i")
print("contains exactly one zero of Y.")


# Direct check near the first nonzero double root, with rational complex pairs.
def add(z,w):
    return z[0]+w[0],z[1]+w[1]


def mul(z,w):
    return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]


def scale(z,c):
    return z[0]*c,z[1]*c


def horner(c,t):
    v=(Q(0),Q(0))
    for z in reversed(c):
        v=add(mul(v,t),z)
    return v


def norm2(z):
    return z[0]*z[0]+z[1]*z[1]


a=(Q('3.827447105799947'),Q('4.005701315943402'))
w=(Q('1.238693559609000'),Q('-.494335105247697'))
assert norm2(a)<Q('5.6')**2 and norm2(w)<Q('1.35')**2
g=coeffs(Q(slope,2**350),192)
vals=[horner([(g[j],0) for j in range(192)],a),
      horner([(g[j]*j,0) for j in range(1,192)],a)]
assert 2*sum(j*d[j]*6**j for j in (192,193)) < Q(1,2**150)
assert Q(6**2*(2*192+1),4*192*193)<Q(1,2)
M=sum((j+1)*d[j]*6**j for j in range(192))+1
assert M<2**20
major=[M,M]
for j in range(1,64):
    den=(2*j)*(2*j+1)*(2*j+2)
    vals.append(scale(add(vals[j-1],scale(mul(a,vals[j]),2*j)),Q(1,den)))
    major.append((major[j-1]+12*j*major[j])/den)
# Both initial values have absolute error < 2^-149, so the error
# at index j is bounded by 2^-149 times major[j].
def term(j):
    return major[j]*(2*j+1)**2*4**j
assert sum(term(j) for j in range(65))*Q(1,2**149)<Q(1,10**24)
assert 2*(term(63)+term(64)) < Q(1,10**24)
assert 2*(Q(16,8*64**3)+Q(6*4,4*64**2)) < Q(1,4)
t=scale(mul(w,w),-1)
F=horner(vals,t)
Fw=scale(mul(w,horner([scale(vals[j],2*j) for j in range(1,65)],t)),-1)
H=scale(horner([scale(vals[j],2*j*(2*j-1)) for j in range(1,65)],t),-1)
assert norm2(F)<Q('1.9e-15')**2 and norm2(Fw)<Q('1.9e-15')**2
assert norm2(H)>Q('2.1')**2
print("Nonzero collision center checked, |G|,|Gw| < 2e-15, |Gww| > 2.")
# Remaining scalar inequalities.  Decimal constants passed to Q are exact.
def exp_bounds(x):
    assert 0<=x<=40
    t=Q(1)
    s=Q(1)
    for k in range(1,101):
        t*=Q(x)/k
        s+=t
    return s,s+t*x/101/(1-Q(x)/102)


def atan_bounds(x):
    t=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(20))
    return t,t+x**41/41


m,n=atan_bounds(Q(1,5))
u,v=atan_bounds(Q(1,239))
pl,ph=Q('3.14159'),Q('3.14160')
assert pl<16*m-4*v<16*n-4*u<ph   # Machin's identity
b=Q('4.02')
# Piecewise C1 weight in the two-sided estimate, B >= 3.
assert (Q(4,27))**2*(9-Q(3,2))**3>(Q(2,3)+2)**2
assert Q(4,27)**2*(b*b-Q(3,2))**3<81
edge=Q('4.52')
assert (edge+2)**2+b*b<64
for x,y in ((Q('3.6'),Q(2)),(b,Q('3.6'))):
    assert (Q(2,3)*exp_bounds((edge*edge-x*x)/4)[0])**2>4*ph/y
assert Q('3.00')-2*pl/b<Q('1.54')
assert (Q('1.54')**2+Q('1.21')**2)*(edge**2+b**2)<16*pl**2

c=Q('4.55')
assert (1/b**2-1/c**2)*(4*c)**2-b**2/(2*(4*c)**2)>0
assert ((1/b**2-1/c**2)*(4*c)**2-b**2/(2*(4*c)**2))**2>b**2*(1+18/(4*c)**2)
assert c*c+Q(18,16)<25
assert (8-b*b/18)**2>3*b*b
assert Q('.65')**2>Q(27,64)
assert Q('.94')**4*(1+b*b/64)<1
assert Q('.94')/exp_bounds((3+Q('.65')*b)**2/(16+b*b/4))[1]>Q('.19')
assert ((Q(27,64))**2+6*Q(27,512)+Q(3,64))/4<Q('.14')

p0=Q(31,32)
assert 3*p0**2-1-Q(75,256)>0
assert 5*(3*p0**2-1-Q(25,256))>b*p0+c and 30*p0>b
assert -p0*Q(63,64)+b*b/(192*p0)<-Q(3,4)
assert 12-(39+5*b)/16>5
assert Q(3,4)/p0+b*b/(192*p0**2)<Q('.87')
p=Q('.97')
assert 1-Q('.87')/16>p*p
assert 1-(Q('.75')+5*b/16)/(32*p**3)>Q('.93')
assert 1+(5+5*b/16)/(32*p**3)<Q('1.25')
assert (15*p+b/2)/(Q('.93')*p*p*16)<Q('1.2')
assert (1+(5/(16*p))**2)/(Q('.93')**3*(16*p**2)**2)<Q('.08')**2
assert Q(1,4)/(Q('.93')*16*p*p)**2<Q('.0013')
assert Q('.93')*(16*p*p)**2>25
assert 1-Q('.75')/Q('.93')>Q('.19')
assert Q('.6')**5>Q('.278')**2 and 9*ph/16<Q('1.33')**2
assert (Q('.08')/Q('.6')**2+Q('.0013')*Q('1.33')/Q('.278')
        +1/(Q('.95')*exp_bounds(Q('4.75'))[0])+1/(5*exp_bounds(25)[0]))<Q('.25')
assert pl*pl>Q('1.41')**4*(1+Q('1.2')**2)
assert (b+c)**2+Q('1.25')**4<76 and c*c<22
assert 640/exp_bounds(22)[0]<Q('.01')
assert Q('1.25')*Q('1.375')**2<Q('1.54')**2
assert Q('1.25')*Q('1.54')**2*(Q('1.375')+Q(5,16))<10
assert Q('1.46')**2>1+Q(18,16)
assert (b+Q('1.46'))**2+Q('1.25')**4<36
assert Q('1.54')/Q('1.1')*(8/exp_bounds(33)[0]+Q('3.55')/exp_bounds(5)[0])<1
assert 4*ph<Q('3.55')**2
assert exp_bounds(Q('.6'))[1]<Q('1.823')
assert Q('.206')+(6*Q('.106')+Q('1.5')*Q('.081'))/2<Q('.6')
assert 2*(Q(1,32)+Q('0.0001'))**2<Q('.05')**2
assert Q("18.2")**2+18 < 19**2
assert 6642*6336==42083712
assert 32*(10000*19+40057)*256+320000<2**31
assert 602**3<2**31 and 2*19**2*65536<2**26
assert 256**5*(2*19**4+32*19**2*25+5**4+2*19**2*5**3)<2**61
print("Scalar comparisons passed.")


