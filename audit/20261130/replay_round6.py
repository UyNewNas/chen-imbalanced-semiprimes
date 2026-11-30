"""Independent small replay for 1106 audit. No external data dependencies.
Verifies derivative numerator endpoint, I1 and fifth-grid counts.
Does NOT verify 3.7m G1 cells or G2/G3 witnesses.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext

def dec(x, p=32):
    with localcontext() as c:
        c.prec=p
        return str(Decimal(x.numerator)/Decimal(x.denominator))

def ceildiv(a,b): return -(-a//b)

def log_interval_scaled(x, Q=2**112, terms=48):
    assert 1 <= x <= 3
    z=(x-1)/(x+1)
    lo=z.numerator*Q//z.denominator
    hi=ceildiv(z.numerator*Q,z.denominator)
    lo2=lo*lo//Q; hi2=ceildiv(hi*hi,Q)
    a,b=lo,hi; L=U=0
    for j in range(terms):
        L+=2*a//(2*j+1); U+=ceildiv(2*b,2*j+1)
        a=a*lo2//Q; b=ceildiv(b*hi2,Q)
    # z <= 1/2; 2/(1-z^2) <= 8/3 < 3
    U+=ceildiv(3*b,2*terms+1)
    return L,U

# G1 derivative N(s)=s^2(-Fbar'(s)), s in [3,5].
# A(s)=1+integral_3^s log(t-2)/(t-1) dt; integrand increasing.
# The left Darboux integral lower bound plus directed logarithm rounding.
m=4096; Q=2**112
A=Q; rows=[]
for j in range(2*m+1):
    lo,hi=log_interval_scaled(F(m+j,m),Q)
    n=A-ceildiv((3*m+j)*hi,2*m+j)
    rows.append(n)
    if j<2*m: A+=lo//(2*m+j)
endpoint=F(rows[-1],Q)
old=F(19821997013242695217835,604462909807314587353088)
assert min(rows)>0 and endpoint>=old
print('G1 derivative table: all 8193 independent lower endpoints positive; N(5)>=',dec(endpoint))
print('old N(5) lower endpoint:',dec(old),'improvement:',dec(endpoint-old))

# I1 = 4/Theta integral_0^h log(1+t)/(2+t) dt.
# For 0<=t<=h<1, alternating series of log and reciprocal can be
# multiplied because their lower bounds are nonnegative.
Theta=F(299,500);rho=F(19,96);h=Theta/rho-3
assert h==F(51,2375)
def iprod(a,b):
    return sum(x*y*h**(i+j+1)/(i+j+1) for i,x in enumerate(a) for j,y in enumerate(b))
def lp(m):return [F(0)]+[F((-1)**(k+1),k) for k in range(1,m+1)]
def rp(m):return [F((-1)**k,2**(k+1)) for k in range(m)]
Ilo=4/Theta*iprod(lp(16),rp(16)); Ihi=4/Theta*iprod(lp(15),rp(15))
assert Ilo<=Ihi < F(76020940667,10**14)
print('I1 bounds:',dec(Ilo),dec(Ihi),'upper slack:',dec(F(76020940667,10**14)-Ihi))

assert 292633*64==18728512
assert 43236+1720184==1763420
assert 30+15+13+29==87
assert 87*86//2==3741
print('Fifth/eighth count identities pass (not a replay of the saved rows).')
print('PASS_LOCAL_ROUND6_REPLAY')
