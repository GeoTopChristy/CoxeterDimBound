"""Polynomial identities for section 3 of the appendix of lemma.md, standard library only.
These are identities after clearing all denominators. A grid with more distinct
points than each variable's degree proves equality by univariate interpolation.
No sampling of the geometric feasible set is needed.
"""
from itertools import product
if not __debug__: raise RuntimeError('Enable assertions')
def check_algebra():
    # K,t,w each have degree <= 6. Both y variables are affine.
    grid=range(-3,4)
    count=0
    for K,t,w,x,y in product(grid,grid,grid,(0,1),(0,1)):
        S2,D2=1-K*K,1-t*t
        R2=S2*D2+(w-K)**2
        a=t*t-w*w
        b=w-K*t*t
        # S D L T = b/t and (S D L)^2=R^2.
        assert t*t*R2-b*b==D2*a
        # D^2 S^2 t D L^2 (mu - T Y)
        left=t*R2*(1-t*x)-b*(D2*(y-K*x)+(w-K)*(t-x))
        assert left==D2*(t*(1-K*w)-a*x-b*y)
        # Square of S^2 t D L^2 sqrt(1-T^2), after cancellation.
        assert R2*(t*t*R2-b*b)==D2*R2*a
        # Two factorizations that must be used together.
        assert (a+b-t*(1-K*w))==(t-w)*((1-K)*t+w-1)
        assert S2*b-K*R2==(w-K)*(1-K*w)
        assert w*(1-K*w)-b==K*a
        assert (1-w)*(t+w)-(t-w)*(1+w)==2*w*(1-t)
        count+=1
    # 4/(3sqrt(3))<1, 1/(2+sqrt(2))+sqrt(2)/2=1.
    assert 16<27
    # The nonnegative root r of r^2=2 satisfies (2+r)(2-r)=2.
    # For 2 sqrt(K(1-K)/(1+K)) <= 1, 4K^2-3K+1 has negative discriminant.
    assert 9-16<0
    # A concrete counterexample to bounding the constant alone:
    # K=4/5, w=9/10, t=99/100. It is positive after clearing denominators.
    assert (99-90)*((100-80)*99+100*(90-100))>0
    print('Algebraic identities checked on',count,'interpolation points')
if __name__=='__main__':check_algebra()
