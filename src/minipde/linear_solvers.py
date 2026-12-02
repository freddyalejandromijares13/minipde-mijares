from dataclasses import dataclass
import time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

@dataclass
class SolverResult:
    x: np.ndarray
    converged: bool
    iterations: int
    residual_history: list[float]
    elapsed: float
    method: str

@dataclass
class TridiagonalSystem:
    """Sistema lineal tridiagonal A u = b almacenado por diagonales.

    Convención (la misma que usa ``thomas``), para un sistema de n incógnitas:
    - ``lower[i-1] = A[i, i-1]``, para i = 1, ..., n-1  -> longitud n-1
    - ``diag[i]    = A[i, i]``,   para i = 0, ..., n-1  -> longitud n
    - ``upper[i]   = A[i, i+1]``, para i = 0, ..., n-2  -> longitud n-1
    - ``b[i]``: segundo miembro                          -> longitud n
    """
    lower: np.ndarray
    diag: np.ndarray
    upper: np.ndarray
    b: np.ndarray

    def __post_init__(self):
        self.lower = np.asarray(self.lower, dtype=float)
        self.diag = np.asarray(self.diag, dtype=float)
        self.upper = np.asarray(self.upper, dtype=float)
        self.b = np.asarray(self.b, dtype=float)
        n = self.diag.size
        if self.diag.ndim != 1 or n < 2:
            raise ValueError("diag must be one-dimensional with at least 2 entries")
        if self.lower.shape != (n - 1,) or self.upper.shape != (n - 1,):
            raise ValueError("lower and upper must have length n-1")
        if self.b.shape != (n,):
            raise ValueError("b must have length n")

    @classmethod
    def zeros(cls, n: int) -> "TridiagonalSystem":
        """Crea un sistema de n incógnitas con todas las entradas a cero."""
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 2:
            raise ValueError("n must be an integer >= 2")
        return cls(np.zeros(n - 1), np.zeros(n), np.zeros(n - 1), np.zeros(n))

    @property
    def n(self) -> int:
        """Número de incógnitas."""
        return self.diag.size

    def to_sparse(self):
        """Devuelve A como matriz dispersa CSR (para spsolve, residuo, etc.)."""
        return sparse.diags([self.lower, self.diag, self.upper], [-1, 0, 1], format="csr")

    def solve_thomas(self) -> np.ndarray:
        """Resuelve A u = b con el algoritmo de Thomas, sin formar la matriz."""
        return thomas(self.lower, self.diag, self.upper, self.b)


def _relres(A,x,b):
    r=b-A@x; d=np.linalg.norm(b)
    return float(np.linalg.norm(r)/(d if d else 1.0))

def thomas(lower,diag,upper,b):
    a=np.array(lower,float,copy=True); d=np.array(diag,float,copy=True)
    c=np.array(upper,float,copy=True); q=np.array(b,float,copy=True)
    n=d.size
    for i in range(1,n):
        m=a[i-1]/d[i-1]; d[i]-=m*c[i-1]; q[i]-=m*q[i-1]
    x=np.empty(n); x[-1]=q[-1]/d[-1]
    for i in range(n-2,-1,-1): x[i]=(q[i]-c[i]*x[i+1])/d[i]
    return x

def solve_linear_system(A,b,method='auto',tol=1e-10,maxiter=10000,x0=None):
    b=np.asarray(b,float); n=b.size
    if method=='auto': method='sparse_direct' if sparse.issparse(A) else 'dense_direct'
    t=time.perf_counter(); hist=[]
    if method=='dense_direct':
        x=np.linalg.solve(np.asarray(A),b); hist=[_relres(A,x,b)]; ok=True; it=1
    elif method=='sparse_direct':
        x=spsolve(A,b); hist=[_relres(A,x,b)]; ok=True; it=1
    elif method in {'jacobi','gauss_seidel'}:
        M=A.tocsr() if sparse.issparse(A) else np.asarray(A)
        x=np.zeros(n) if x0 is None else np.array(x0,float,copy=True)
        diag=M.diagonal() if sparse.issparse(M) else np.diag(M)
        if np.any(diag==0): raise ValueError('zero on diagonal')
        ok=False
        for k in range(1,maxiter+1):
            if method=='jacobi':
                r=b-M@x; xnew=x+r/diag
            else:
                xnew=x.copy()
                for i in range(n):
                    row=M.getrow(i).toarray().ravel() if sparse.issparse(M) else M[i]
                    xnew[i]=(b[i]-row[:i]@xnew[:i]-row[i+1:]@x[i+1:])/diag[i]
            x=xnew; hist.append(_relres(M,x,b))
            if hist[-1] <= tol: ok=True; break
        it=k
    elif method=='thomas':
        D=A.toarray() if sparse.issparse(A) else np.asarray(A)
        x=thomas(np.diag(D,-1),np.diag(D),np.diag(D,1),b)
        hist=[_relres(A,x,b)]; ok=True; it=1
    else: raise ValueError(f'unknown method: {method}')
    return SolverResult(np.asarray(x),ok,it,hist,time.perf_counter()-t,method)
