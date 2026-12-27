"""Two numerical checks at a straight rod. The production dynamics are not modified."""
import numpy as np
from conditions import params, N

d = 3*N
R = np.eye(d)  # mobility divided by the single-bead self mobility
for i in range(N):
    for j in range(N):
        if i == j:
            continue
        r = 2*abs(i-j)
        R[3*i:3*i+3,3*j:3*j+3] = (np.eye(3)*(1+2/(3*r*r)) +
                                     np.diag([1-2/r**2,0,0]))*3/(4*r)

off = R - np.eye(d)
eps = off.sum()/(d*(d-1))
aux = (d-1)*eps**2-(d-2)*eps
beta = (1-np.sqrt(1-aux))/aux
A = np.eye(d)+beta*off
A /= np.linalg.norm(A,axis=1)[:,None]
tea = A @ A.T
print('TEA beta, transverse covariance of beads 1 and 2 (TEA, RPY):',
      beta, tea[1,4], R[1,4])
print('max abs error of the normalized TEA diagonal:',abs(tea.diagonal()-1).max())

# Along a straight rod the quadratic transverse energy is kb/16 ||D2 y||^2.
D2 = np.diff(np.eye(N),n=2,axis=0)
K = D2.T @ D2
print('largest eigenvalue of D2.T D2:',np.linalg.eigvalsh(K)[-1])
for mode, M in [('HI',R[1::3,1::3]), ('FD',np.eye(N))]:
    for sub in [1,2]:
        p = params(30,10000,mode,1,100,substeps=sub)
        L = np.linalg.cholesky(M)
        freq = np.linalg.eigvalsh(L.T @ K @ L)[-1]*p['kb']/(8*6*np.pi)
        print(mode,'dt divisor',sub,'dt times highest isolated bending rate:',p['dt']*freq)
