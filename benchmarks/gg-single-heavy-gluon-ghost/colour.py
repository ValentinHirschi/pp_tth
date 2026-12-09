"""Exact SU(3) colour-coordinate check with sparse Gell-Mann generators."""
from functools import lru_cache
from itertools import permutations
import sympy as sp


@lru_cache(maxsize=1)
def tensors():
    h=sp.Rational(1,2)
    root=sp.sqrt(3)
    T=[]
    for a,i,j in [(0,0,1),(3,0,2),(5,1,2)]:
        T.extend([((a,i,j),h),((a,j,i),h),((a+1,i,j),-sp.I*h),((a+1,j,i),sp.I*h)])
    T.extend([((2,0,0),h),((2,1,1),-h),((7,0,0),root/6),((7,1,1),root/6),((7,2,2),-root/3)])
    f=[]
    for ids,v in [((0,1,2),1),((0,3,6),h),((0,4,5),-h),((1,3,5),h),((1,4,6),h),
                  ((2,3,4),h),((2,5,6),-h),((3,4,7),root*h),((5,6,7),root*h)]:
        for perm in permutations(range(3)):
            inversions=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
            f.append((tuple(ids[i] for i in perm),(-1)**inversions*v))
    return {'T':T,'f':f,'d':[((i,i),1) for i in range(3)]}


def component(factors,external):
    def contract(todo,known):
        if not todo: return 1
        pos=max(range(len(todo)),key=lambda j:sum(x in known for x in todo[j][1]))
        kind,labels=todo[pos]
        rest=todo[:pos]+todo[pos+1:]
        total=0
        for indices,val in tensors()[kind]:
            assignment=dict(zip(labels,indices))
            if any(assignment[k]!=n or known.get(k,n)!=n for k,n in zip(labels,indices)):
                continue
            total+=val*contract(rest,known|assignment)
        return total
    return sp.expand(contract(factors,dict(zip(('A','B','i','j'),external))))


def coordinates(factors):
    expanded=[]
    for i,(kind,labels) in enumerate(factors):
        if kind=='ff':
            a,b,c,d=labels
            contracted=('adjoint',i)
            expanded.extend([('f',(a,b,contracted)),('f',(c,d,contracted))])
        elif kind!='delta':
            expanded.append((kind,labels))
    delta=component(expanded,(0,0,2,2))
    symmetric=4*(component(expanded,(0,0,0,0))-delta)
    antisymmetric=4*component(expanded,(0,1,0,0))/sp.I
    values=[(symmetric+antisymmetric)/2,(symmetric-antisymmetric)/2,delta]
    return [[str(sp.re(x)),str(sp.im(x))] for x in values]
