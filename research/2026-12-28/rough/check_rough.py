"""Arithmetic companion for Rough-Ordered-Pairs.tex. Python 3.10+."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")
# A monomial is represented by its exponents in X, L and K.
def add(a, b):
    return tuple(x+y for x,y in zip(a,b))

def scale(c, a):
    return tuple(c*x for x in a)

def exponents(a):
    # Balance the terms *before* multiplying by the dilation factor X.
    main=(Q(5,3),Q(1),Q(1,2))
    leak=(Q(5,3)+Q(5,6),Q(1,2),Q(1))
    d=scale(1/(1+a/2),add(main,scale(-1,leak)))
    v=add(main,scale(a/2-1,d))
    assert v==add(leak,scale(a,d))
    X,L,K=add((1,0,0),v)
    assert X>=Q(8,3) and d[0]<0 and d[2]<0
    assert X/3==Q(7,6)-5*a/(9*(2+a))
    assert L==Q(1,2)+a/(2+a)
    assert K==2/(2+a)
    assert (1-X/3)/K==(7*a-6)/36
    assert (1-L)/K==(2-a)/4
    return X/3,L,K

# Explicit cutoffs at which the shell powers are maximal.
assert 6-Q(5,2)*2<=Q(5,3)
assert 2-Q(3,2)*Q(2,9)==Q(5,3)
assert 2-Q(5,2)*Q(2,15)==Q(5,3)
assert 3-Q(7,2)*Q(29,60)<Q(5,3)
assert max(Q(1,9),Q(2,15))<Q(1,6)
assert Q(2)-Q(2,3)/2==Q(5,3)
assert -1+Q(2,3)==-Q(1,3) and -Q(1,2)<-Q(1,3)
for j in range(1,351):
    exponents(Q(j,350))
for a,correct in [(Q(6,7),(1,Q(4,5),Q(7,10))),
                  (Q(1),(Q(53,54),Q(5,6),Q(2,3)))]:
    e=exponents(a)
    assert e==correct
    print("modulus",a,"powers Z L K",*e)
print("shell breakpoints and 350 exponent checks passed")

def finite(p):
    # X=2^(6p), B=4^(-j), u=4^(-i), e=4^(-k).
    # Divide the level sum by X^(5/3). Use the sample bound at small
    # depth, and the lesser of the sample and the arc bound elsewhere.
    top=1<<(10*p)
    total=[]
    for j in range(3*p+1):
        vals=[]
        for i in range((6*p-2*j)//3+1):
            samples=1<<(6*p-2*j-2*i)
            arc=Q(1,4**(i+j))*(1<<(4*p))+(1<<(2*p))
            count=samples if j>2*p else min(samples,arc)
            vals.append(count*(1<<(6*p+j+i)))
        total.append((sum(vals),sum(vals[:1])))
    # A deliberately enlarged resonant range of five depths.
    z=sum(b for a,b in total)
    ans=max(z+sum(a-b for a,b in total[max(k-2,0):k+3]) for k in range(len(total)))
    assert ans<40*top
    return ans/top

for p in [1,2,4,8,16,32,64]:
    z=finite(p)
    print("dyadic p",p,"scaled sum below",int(z*1000+1),"/ 1000")
print("PASS")
