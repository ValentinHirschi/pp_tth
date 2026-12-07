"""Exact Lorentz identity for the two-gluon contact bubble at axial ttH kinematics."""
from fractions import Fraction as F
from itertools import permutations, product
import json


def dot(a, b):
    return a[0] * b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))


def minus(a, b):
    return [x-y for x, y in zip(a, b)]


def axial(w, p, r):
    return [z-dot(w,r)*x/dot(p,r)-dot(w,p)*y/dot(p,r) for z,x,y in zip(w,p,r)]


def contracted_three(a, b, j, k, ell, q):
    return (dot(a,b)*dot(j,minus(k,ell)) + dot(b,j)*dot(a,minus(ell,q))
            + dot(j,a)*dot(b,minus(q,k)))


def verify_colour():
    # Each entry is twice f^{abc}, as an integer pair u+v sqrt(3).
    # Signs follow [T^a,T^b]=i f^{abc} T^c and Tr(T^a T^b)=delta^{ab}/2.
    ordered = {(1,2,3):(2,0),(1,4,7):(1,0),(1,5,6):(-1,0),
               (2,4,6):(1,0),(2,5,7):(1,0),(3,4,5):(1,0),
               (3,6,7):(-1,0),(4,5,8):(0,1),(6,7,8):(0,1)}
    f = {}
    for indices, (u,v) in ordered.items():
        for ijk in permutations(indices):
            sign = (-1)**sum(ijk[i]>ijk[j] for i,j in ((0,1),(0,2),(1,2)))
            f[ijk] = (sign*u,sign*v)
    def mul(x,y):
        return x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0]
    count=0
    for a,b,c in product(range(1,9),repeat=3):
        channels=[[0,0] for _ in range(3)]
        for (m,n,external), z in f.items():
            if external!=c:
                continue
            for e in range(1,9):
                contractions = (((a,b,e),(m,n,e)),((a,m,e),(n,b,e)),((a,n,e),(b,m,e)))
                for channel,(first,second) in zip(channels,contractions):
                    if first in f and second in f:
                        x,y=mul(z,mul(f[first],f[second]))
                        channel[0]+=x
                        channel[1]+=y
        tree=f.get((a,b,c),(0,0))
        for channel,multiple in zip(channels,(12,-6,-6)):
            assert channel==[multiple*x for x in tree]
            count+=1
    return count


def verify():
    checks = 0
    axial_zeros = 0
    nonzero_controls = 0
    for d in range(4, 11):
        # Two non-collinear incoming lightlike momenta, including a nonzero
        # total spatial momentum. Each of the independent polarization axes is
        # tested; the two initial top-spin indices may generate any current J.
        p = [F(x) for x in [5,3,4,0] + [0]*(d-4)]
        r = [F(x) for x in [13,-5,0,12] + [0]*(d-4)]
        q = [x+y for x,y in zip(p,r)]
        unit = [[F(i==j) for i in range(d)] for j in range(d)]
        for t in (1,2):
            k = [F((i+1)*(i+2)-7*t, 3*t+1) for i in range(d)]
            ell = [-x-y for x,y in zip(k,q)]
            for physical in (False, True):
                basis = [axial(w,p,r) for w in unit] if physical else unit
                for a in basis:
                    for b in basis:
                        for j in unit:
                            # f^{mnc} on the loop selects the antisymmetric
                            # two-index metric from the four-gluon vertex.
                            direct = contracted_three(a,b,j,k,ell,q) - contracted_three(b,a,j,k,ell,q)
                            analytic = -3*(dot(b,j)*dot(a,q) - dot(a,j)*dot(b,q))
                            assert direct == analytic
                            checks += 1
                            if physical:
                                assert direct == 0
                                axial_zeros += 1
                            elif direct:
                                nonzero_controls += 1
    return {'exact_ordered_SU3_colour_channel_identities':verify_colour(),
            'spin_dimensions':list(range(4,11)), 'loop_vectors_per_dimension':2,
            'exact_rational_lorentz_identities':checks, 'exact_axial_zeros':axial_zeros,
            'nonzero_unprojected_component_controls':nonzero_controls}


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
