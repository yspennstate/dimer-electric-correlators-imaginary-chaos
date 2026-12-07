"""Symmetric Toeplitz recursion and Barnes-G product for the square-lattice constant."""
import cmath
import math

from check_staircases import det


def barnes_pair(s):
    a=s*s
    log_g=-(1+0.5772156649015328606)*a
    log_g+=math.fsum(k*math.log1p(-a/(k*k))+a/k for k in range(1,20001))
    return math.exp(log_g)


def correlations(s, lengths):
    angle=math.pi*s
    t=[complex(math.cos(angle))]
    for k in range(1,max(lengths)):
        sign=(0,1,0,-1)[k%4]
        t.append(2j*math.sin(angle)*sign/(math.pi*k))
    coeff=[]
    variance=t[0]
    log_det=cmath.log(variance)
    values={1:cmath.exp(log_det)}
    for m in range(1,len(t)):
        residual=t[m]+sum(a*t[m-j] for j,a in enumerate(coeff,1))
        reflection=-residual/variance
        coeff=[a+reflection*b for a,b in zip(coeff,reversed(coeff))]+[reflection]
        variance*=1-reflection**2
        log_det+=cmath.log(variance)
        if m+1 in lengths:
            values[m+1]=cmath.exp(log_det)
    for n in (8,11):
        direct=det([[t[abs(i-j)] for j in range(n)] for i in range(n)])
        assert abs(values[n]-direct)<1e-10
    return values


def main():
    lengths=(8,11,128,256,512,1024)
    print('s     length    measured pair constant    predicted       ratio')
    for s in (.1,.25,1/3,.425,.475):
        g=barnes_pair(s)
        predicted=2**(-s*s)*g*g
        rows=correlations(s,lengths)
        for n in lengths[2:]:
            measured=rows[n].real*(math.sqrt(2)*n)**(2*s*s)
            print(f'{s:.4f} {n:6} {measured:20.9f} {predicted:14.9f} {measured/predicted:11.7f}')
        # Richardson extrapolation from the even lengths 512 and 1024; the relative
        # error decays like l^(-2(1-2s)) with sign (-1)^l, so only even lengths are used.
        v={n: rows[n].real*(math.sqrt(2)*n)**(2*s*s) for n in (512,1024)}
        q=2**(2*(1-2*s))
        print(f'{s:.4f}  Richardson(512,1024) {(q*v[1024]-v[512])/(q-1):.11f} {predicted:14.9f}')
    s=.5
    # Use the exact Cauchy determinant recurrence, independently of Levinson.
    log_d=0.
    for m in range(513):
        if m in (32,64,128,256,512):
            normalized=math.exp(2*log_d)*math.sqrt(2*math.sqrt(2)*m)
            target=2*2**(-.25)*barnes_pair(.5)**2
            print(f'endpoint length {2*m:4}, measured {normalized:.9f}, predicted {target:.9f}')
        log_d+=2*math.lgamma(m+1)-math.lgamma(m+.5)-math.lgamma(m+1.5)


if __name__=='__main__':
    main()
