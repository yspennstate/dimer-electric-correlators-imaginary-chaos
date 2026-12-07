"""Check diagonal and mixed-parity kernels from a periodic Fourier inverse."""
from cmath import exp
from functools import lru_cache
from itertools import product
from math import pi, sin


def det(matrix):
    a = [list(row) for row in matrix]
    ans = 1+0j
    for i in range(len(a)):
        k = max(range(i,len(a)),key=lambda n:abs(a[n][i]))
        if abs(a[k][i]) < 1e-18:
            return 0j
        if k != i:
            a[i],a[k]=a[k],a[i]
            ans=-ans
        pivot=a[i][i]
        ans*=pivot
        for j in range(i+1,len(a)):
            ratio=a[j][i]/pivot
            for k in range(i+1,len(a)):
                a[j][k]-=ratio*a[i][k]
    return ans


class Inverse:
    def __init__(self, size):
        self.n=size
        self.z=[exp(2j*pi*j/size) for j in range(size)]

    @lru_cache(maxsize=None)
    def at(self, a, c):
        # Exact inner sum over all n-th roots, evaluated by a geometric series.
        total=0j
        for z in self.z:
            A=1+1j/z
            B=1j+1/z
            if abs(A)>=abs(B):
                t=-B/A
                inner=t**(c%self.n)/(A*(1-t**self.n))
            else:
                t=-A/B
                inner=t**((-c-1)%self.n)/(B*(1-t**self.n))
            total+=z**a*inner
        return total/self.n

    def edge(self, white, black):
        x=white[0]-1-black[0]
        y=white[1]-black[1]
        assert (x+y)%2==0
        return self.at((x+y)//2,(x-y)//2)


def edges(corner):
    x,y=corner
    neighbours=[((x,y-1),1j),((x+1,y),1)]
    if (x+y)%2==0:
        return [(corner,w,k) for w,k in neighbours]
    return [(b,corner,k) for b,k in neighbours]


def kernel(inverse, row, col):
    rs=[(w,k) for _,w,k in edges(row)] if sum(row)%2==0 else [(row,1)]
    cs=[(b,k) for b,_,k in edges(col)] if sum(col)%2 else [(col,1)]
    return sum(a*b*inverse.edge(w,v) for w,a in rs for v,b in cs)


def explicit_occupancy(inverse, corners):
    total=0j
    for choice in product(*[edges(v) for v in corners]):
        total+=det([[wi*inverse.edge(w,b) for b,_,_ in choice] for _,w,wi in choice])
    return total


def projection(delta):
    if delta==0:
        return 0.5
    return exp(1j*pi*delta/2)*sin(pi*delta/2)/(pi*delta)


def main():
    for size in (151,501,1501):
        inverse=Inverse(size)
        for parity in (0,1):
            corners=[(j+parity,j) for j in range(6)]
            m=[[kernel(inverse,i,j) for j in corners] for i in corners]
            # Reversing the Fourier convention only conjugates the projection.
            err=min(max(abs(m[i][j]-projection(sign*(i-j))) for i in range(6) for j in range(6))
                    for sign in (-1,1))
            assert err < 2/size
            print(f'torus period {size}, corner parity {parity}: maximum diagonal-block error {err:.7g}')
        corners=[(0,0),(1,1),(16,3),(17,4),(10,10)]
        aggregate=det([[kernel(inverse,i,j) for j in corners] for i in corners])
        discrepancy=abs(aggregate-explicit_occupancy(inverse,corners))
        assert discrepancy<1e-12
        print(f'five-centre mixed-parity determinant versus 32 edge selections: error {discrepancy:.3g}')
    for length in (5,12,31,64):
        P=[[projection(i-j) for j in range(length)] for i in range(length)]
        var=length/2-sum(abs(z)**2 for row in P for z in row)
        for theta in (pi/3,pi):
            characteristic=abs(det([[(i==j)+(exp(1j*theta)-1)*P[i][j] for j in range(length)]
                                    for i in range(length)]))
            bound=exp(-2*sin(theta/2)**2*var).real
            assert characteristic <= bound+1e-13
            print(f'length {length}, angle/pi {theta/pi:.5g}, modulus {characteristic:.7g}, bound {bound:.7g}')


if __name__=='__main__':
    main()
