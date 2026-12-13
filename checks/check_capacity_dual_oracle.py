"""Small algebra checks for the finite-table dual filter. No covering assumption."""
from itertools import product
import numpy as np
from math import pi


def theta_checks():
    rng=np.random.default_rng(431)
    count=0
    for d in (1,2,3):
        table=np.array(list(product(range(-5,6),repeat=d)))
        def theta(x):
            p=table+x
            return np.exp(-pi*np.sum((p@B)*p,axis=1)).sum()
        for _ in range(20):
            q=rng.normal(size=(d,d))
            B=0.93*np.eye(d)+q@q.T
            x,y=rng.uniform(-0.45,0.45,size=(2,d))
            def cosets(x):
                return np.array([np.exp(-0.5*pi*np.sum(
                    ((2*table+c+x)@B)*(2*table+c+x),axis=1)).sum()
                    for c in product((0,1),repeat=d)])
            p,m=cosets(x+y),cosets(x-y)
            np.testing.assert_allclose(p@m,theta(x)*theta(y),rtol=1e-10)
            np.testing.assert_allclose(p@p,theta(x+y)*theta(0),rtol=1e-10)
            assert (p@m)**2 <= (p@p)*(m@m)+1e-11
            count+=1
    return count


def matrix_checks():
    rng=np.random.default_rng(1947)
    count=0
    for d in range(1,9):
        for _ in range(64):
            xs=rng.normal(size=(96,d))
            xs=np.concatenate((np.zeros((1,d)),xs,-xs))
            W=rng.normal(size=(d,d))
            B=W@W.T+np.eye(d)
            A=np.linalg.inv(B)
            weights=np.exp(-pi*np.sum((xs@B)*xs,axis=1))
            V=xs.T@(weights[:,None]*xs)/weights.sum()
            v=rng.normal(size=d)
            D=np.outer(v,v)/(v@A@v)
            delta=np.dot(A@v,A@v)/(2*v@A@v)
            np.testing.assert_allclose(np.linalg.det(B+D),2*np.linalg.det(B),rtol=1e-10)
            np.testing.assert_allclose(np.trace(A)-np.trace(np.linalg.inv(B+D)),delta,rtol=1e-10)
            new=np.exp(-pi*np.sum((xs@(B+D))*xs,axis=1))
            assert np.log(new.sum()/weights.sum())+1e-11 >= -pi*np.trace(D@V)
            if v@V@v < 2**-26*np.linalg.norm(A@v)**2:
                assert np.log(new.sum()/weights.sum())+2**-20*delta >= 2**-21*delta
            count+=1
    return count


if __name__=="__main__":
    print("theta",theta_checks())
    print("finite table",matrix_checks())
