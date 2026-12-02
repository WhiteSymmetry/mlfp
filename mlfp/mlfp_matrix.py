# SPDX-License-Identifier: MIT
r"""
Matrix-valued Mittag-Leffler function evaluation.

Computes E_{α,β}^γ(A) for A ∈ ℂ^{n×n} via three methods:

* ``"eigen"``   — eigendecomposition A = VΛV⁻¹ (fast, fails if non-diag)
* ``"schur"``   — Schur-Parlett recurrence (robust, default)
* ``"contour"`` — Cauchy integral over OPC contour (large n, slow)

The default ``"auto"`` tries eigen, falls back to Schur, then to contour.

NEW IN THIS VERSION:
* Asymptotic fallback for large |z| in the complex plane (fixes Stokes blow-ups).
* Spectral radius safety check (warns if ρ(A) exceeds safe limits).
* α=1.0 short-circuit to scipy.linalg.expm.
* Time-stepping (product formula) for large-time fractional evolution.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
import scipy.linalg as sla
from numpy.typing import ArrayLike, NDArray
from scipy.special import gamma as gamma_func

from mlfp.mlfp import (
    MittagLeffler,
    MittagLefflerError,
    _safe_z_limit,
)


# ============================================================================
# Constants
# ============================================================================
SAFE_SPECTRAL_RADIUS = 20.0
ASYMPTOTIC_THRESHOLD = 12.0


# ============================================================================
# Public class
# ============================================================================
@dataclass(slots=True)
class MittagLefflerMatrix:
    r"""
    Matrix-valued Mittag-Leffler evaluator:  E_{α,β}^γ(A).

    Parameters
    ----------
    alpha : float  (α > 0)
    beta  : float  (default 1.0)
    gamma : float  (default 1.0, Prabhakar parameter)
    method : {"auto", "eigen", "schur", "contour"}  (default "auto")
    tolerance : float  (relative accuracy, default 1e-13)
    block_tol : float  (Schur-Parlett clustering tolerance, default 1e-10)
    safe_radius : float (spectral radius warning threshold, default 20.0)

    Examples
    --------
    >>> import numpy as np
    >>> A = np.array([[-1.0, 0.5], [0.5, -2.0]])
    >>> E = MittagLefflerMatrix(alpha=0.5)(A)
    >>> E.shape
    (2, 2)

    >>> # E_{1,1}(A) = exp(A) — sanity check
    >>> A = np.array([[0.1, 0.2], [0.3, 0.4]])
    >>> E = MittagLefflerMatrix(alpha=1.0, beta=1.0)(A)
    >>> assert np.allclose(E, sla.expm(A), rtol=1e-12)
    """

    alpha: float
    beta: float = 1.0
    gamma: float = 1.0
    method: str = "auto"
    tolerance: float = 1e-13
    block_tol: float = 1e-10
    safe_radius: float = SAFE_SPECTRAL_RADIUS

    def __post_init__(self) -> None:
        if not (math.isfinite(self.alpha) and self.alpha > 0.0):
            raise MittagLefflerError("alpha must be positive real.")
        if not math.isfinite(self.beta):
            raise MittagLefflerError("beta must be finite real.")
        if not (math.isfinite(self.gamma) and self.gamma > 0.0):
            raise MittagLefflerError("gamma must be positive real.")
        if self.method not in ("auto", "eigen", "schur", "contour"):
            raise MittagLefflerError(
                f"method must be one of auto/eigen/schur/contour; "
                f"got {self.method!r}"
            )
        if not (0.0 < self.tolerance < 1.0):
            raise MittagLefflerError("tolerance must satisfy 0 < tol < 1.")

    # ------------------------------------------------------------------
    def __call__(self, A: ArrayLike) -> NDArray[np.complex128]:
        """
        Evaluate E^γ_{α,β}(A).

        Parameters
        ----------
        A : array_like, shape (n, n) or (N, n, n)
            Square matrix or batch of square matrices (complex or real).

        Returns
        -------
        ndarray of complex128, same shape as A
        """
        A_arr = np.asarray(A, dtype=np.complex128)
        
        # SPEKTRAL YARICAP GÜVENLİK KONTROLÜ
        # Matris fonksiyonlarında, özdeğerlerin (spectrum) Mittag-Leffler'in
        # karmaşık düzlemdeki asimptotik hatalarına (Stokes fenomeni) maruz kalıp
        # kalmadığını kontrol eder.
        if A_arr.ndim == 2:
            rho_A = float(np.max(np.abs(np.linalg.eigvals(A_arr))))
            if rho_A > self.safe_radius:
                warnings.warn(
                    f"Spectral radius ρ(A)={rho_A:.2f} exceeds safe limit {self.safe_radius}. "
                    f"mlfp_matrix may produce unphysical blow-ups in the complex plane. "
                    f"Consider using time-stepping or a smaller evolution time.",
                    RuntimeWarning
                )
                
        if A_arr.ndim == 2:
            if A_arr.shape[0] != A_arr.shape[1]:
                raise MittagLefflerError(
                    f"A must be square, got {A_arr.shape}"
                )
            return self._eval_single(A_arr)
        elif A_arr.ndim == 3:
            N, n, m = A_arr.shape
            if n != m:
                raise MittagLefflerError(
                    f"each matrix must be square, got {n}×{m}"
                )
            # Batch spectral radius check
            max_rho = 0.0
            for i in range(N):
                rho = float(np.max(np.abs(np.linalg.eigvals(A_arr[i]))))
                if rho > max_rho:
                    max_rho = rho
            if max_rho > self.safe_radius:
                warnings.warn(
                    f"Batch max spectral radius ρ_max={max_rho:.2f} exceeds safe limit {self.safe_radius}.",
                    RuntimeWarning
                )
                
            out = np.empty_like(A_arr)
            for i in range(N):
                out[i] = self._eval_single(A_arr[i])
            return out
        else:
            raise MittagLefflerError(
                f"A must be 2D or 3D, got shape {A_arr.shape}"
            )

    def _mp_series_at(self, z_mp, alpha, beta, gamma):
        """mpmath series for E^γ_{α,β}(z) at current dps (no nested workdps)."""
        import mpmath as _mp
        a_mp = _mp.mpf(alpha)
        b_mp = _mp.mpf(beta)
        g_mp = _mp.mpf(gamma)

        total = _mp.rgamma(b_mp)
        z_power = _mp.mpc(1)
        poch = _mp.mpf(1)
        tol = _mp.mpf(10) ** (-(_mp.mp.dps - 8))

        for k in range(1, 200_000):
            z_power *= z_mp
            poch *= g_mp + k - 1
            term = (
                poch * z_power * _mp.rgamma(a_mp * k + b_mp)
                / _mp.factorial(k)
            )
            total += term
            if term != 0 and abs(term) < abs(total) * tol:
                return total

        raise MittagLefflerError(
            "mpmath series did not converge within 200k terms."
        )

    def _scalar_ml_hp(self, z: complex, dps: int = 25) -> complex:
        """High-precision scalar ML at z (uses mpmath)."""
        import mpmath as _mp
        with _mp.workdps(dps):
            return complex(self._mp_series_at(
                _mp.mpc(z), self.alpha, self.beta, self.gamma,
            ))

    # ------------------------------------------------------------------
    # Dispatcher
    # ------------------------------------------------------------------
    def _eval_single(self, A: np.ndarray) -> np.ndarray:
        # KISA YOL: α=1, β=1, γ=1 -> exp(A)
        # Klasik kuantum mekaniği limiti için scipy'nin optimize edilmiş expm'ini kullan.
        if (abs(self.alpha - 1.0) < 1e-12 and 
            abs(self.beta - 1.0) < 1e-12 and 
            abs(self.gamma - 1.0) < 1e-12):
            return sla.expm(A)

        method = self.method
        if method == "eigen":
            return self._via_eigen(A)
        if method == "schur":
            return self._via_schur(A)
        if method == "contour":
            return self._via_contour(A)
        # auto
        try:
            return self._via_eigen(A)
        except (np.linalg.LinAlgError, MittagLefflerError):
            pass
        try:
            return self._via_schur(A)
        except (np.linalg.LinAlgError, MittagLefflerError):
            pass
        return self._via_contour(A)

    # ------------------------------------------------------------------
    # Scalar fallback — Mittag-Leffler on scalars
    # ------------------------------------------------------------------
    def _scalar_ml(self, z: complex) -> complex:
        """Evaluate E^γ_{α,β}(z) at a single scalar point."""
        # ASİMPTOTİK FALBACK (Garrappa 2015 / Mainardi)
        # mlfp kütüphanesinin karmaşık düzlemde (özellikle sanal eksen ve Stokes sınırlarında)
        # büyük |z| değerlerinde ürettiği 10^61 gibi fiziksel olmayan patlamaları önlemek için,
        # |z| > ASYMPTOTIC_THRESHOLD olduğunda doğrudan asimptotik formüle geçiyoruz.
        if abs(z) > ASYMPTOTIC_THRESHOLD:
            return self._scalar_ml_asymptotic(z)
            
        try:
            ml = MittagLeffler(
                alpha=self.alpha,
                beta=self.beta,
                gamma=self.gamma,
                tolerance=self.tolerance,
            )
            return complex(ml.evaluate_complex(z))
        except Exception:
            # mlfp çökerse mpmath'a düş
            return self._scalar_ml_hp(z, dps=30)

    def _scalar_ml_asymptotic(self, z: complex) -> complex:
        """
        Asymptotic expansion for E_{alpha,beta}^gamma(z) for large |z|.
        
        For gamma=1 (standard ML):
        E_{alpha,beta}(z) ~ 1/alpha * z^{(1-beta)/alpha} * exp(z^{1/alpha}) 
                            - sum_{k=1}^M z^{-k} / Gamma(beta - alpha*k)
                            
        The exponential term is ONLY included if z is within the Stokes sector:
        |arg(z)| < alpha * pi. Outside this sector, only the algebraic decay
        (the sum) remains, which correctly suppresses unphysical blow-ups.
        """
        alpha = self.alpha
        beta = self.beta
        gamma = self.gamma
        
        # Şimdilik sadece standart ML (gamma=1) için tam destek.
        # Prabhakar (gamma != 1) için asimptotik daha karmaşıktır,
        # eğer gamma != 1 ise mpmath'a bırakıyoruz.
        if abs(gamma - 1.0) > 1e-10:
            return self._scalar_ml_hp(z, dps=40)

        arg_z = np.angle(z)
        stokes_angle = alpha * np.pi
        
        # 1. Cebirsel Sönümleme (Algebraic Decay) - Tüm sektörlerde geçerli
        # sum_{k=1}^M z^{-k} / Gamma(beta - alpha*k)
        s = 0.0 + 0.0j
        for k in range(1, 30):
            val = beta - alpha * k
            # Gamma fonksiyonu negatif tam sayılarda ıraksar (kutup).
            # Bu noktalarda terim 0 olmalıdır (rezidü yok).
            if val <= 0 and abs(val - round(val)) < 1e-10:
                term = 0.0 + 0.0j
            else:
                try:
                    g = gamma_func(val)
                    if abs(g) < 1e-300:
                        term = 0.0 + 0.0j
                    else:
                        term = (z ** (-k)) / g
                except Exception:
                    term = 0.0 + 0.0j
            s -= term
            if abs(term) < 1e-16 * max(1.0, abs(s)):
                break
                
        # 2. Üstel Terim (Exponential Term) - Sadece Stokes sektörü içinde
        if abs(arg_z) < stokes_angle + 1e-8:
            # 1/alpha * z^{(1-beta)/alpha} * exp(z^{1/alpha})
            # Python'un ** operatörü principal branch'i döndürür, bu genellikle doğrudur.
            try:
                z_inv_alpha = z ** (1.0 / alpha)
                exp_term = (1.0 / alpha) * (z ** ((1.0 - beta) / alpha)) * np.exp(z_inv_alpha)
                return exp_term + s
            except Exception:
                return s
        else:
            # Sektör dışındaysa (örn. sanal eksen ve alpha < 0.5), 
            # üstel büyüme YOKTUR, sadece cebirsel sönümleme vardır.
            # Bu, mlfp'nin 10^61'lik patlamasını tam olarak iyileştirir.
            return s

    # ------------------------------------------------------------------
    # Method 1: eigendecomposition
    # ------------------------------------------------------------------
    def _via_eigen(self, A: np.ndarray) -> np.ndarray:
        """A = VΛV⁻¹ → f(A) = V f(Λ) V⁻¹."""
        n = A.shape[0]
        if n == 1:
            return np.array([[self._scalar_ml(A[0, 0])]], dtype=complex)

        w, V = np.linalg.eig(A)
        cond_V = np.linalg.cond(V)
        if cond_V > 1e12:
            raise MittagLefflerError(
                f"Eigendecomposition ill-conditioned (cond(V)={cond_V:.1e}); "
                "use method='schur'."
            )

        f_w = np.array([self._scalar_ml(wi) for wi in w], dtype=complex)
        return V @ np.diag(f_w) @ np.linalg.inv(V)

    # ------------------------------------------------------------------
    # Method 2: Schur-Parlett
    # ------------------------------------------------------------------
    def _via_schur(self, A: np.ndarray) -> np.ndarray:
        """
        Schur-Parlett algorithm.

        1. T, Q = schur(A)   →   A = QTQᴴ with T upper triangular
        2. Group near-equal diagonal entries into blocks
        3. F_diag = f(block) directly
        4. F_offdiag via Sylvester: T_ii X - X T_jj = R
        5. Return Q F Qᴴ
        """
        n = A.shape[0]
        if n == 1:
            return np.array([[self._scalar_ml(A[0, 0])]], dtype=complex)

        T, Q = sla.schur(A, output="complex")
        diag = np.diag(T).copy()

        # --- Block partition (eigenvalue clustering) ---
        blocks: list[tuple[int, int]] = []
        i = 0
        while i < n:
            j = i
            while (j < n - 1
                   and abs(diag[j + 1] - diag[i]) < self.block_tol):
                j += 1
            blocks.append((i, j))
            i = j + 1

        F = np.zeros_like(T)

        # --- Diagonal blocks: F_ii = f(T_ii) ---
        for (i0, i1) in blocks:
            block = T[i0:i1 + 1, i0:i1 + 1]
            F[i0:i1 + 1, i0:i1 + 1] = self._block_ml(block)

        # --- Off-diagonal blocks: Parlett recurrence ---
        n_b = len(blocks)
        for d in range(1, n_b):
            for i in range(n_b - d):
                j = i + d
                i0, i1 = blocks[i]
                j0, j1 = blocks[j]

                # R = F_ii T_ij − T_ij F_jj + Σ_{i<k<j}(F_ik T_kj − T_ik F_kj)
                R = (F[i0:i1 + 1, i0:i1 + 1] @ T[i0:i1 + 1, j0:j1 + 1]
                     - T[i0:i1 + 1, j0:j1 + 1] @ F[j0:j1 + 1, j0:j1 + 1])

                for k in range(i + 1, j):
                    k0, k1 = blocks[k]
                    R += (F[i0:i1 + 1, k0:k1 + 1] @ T[k0:k1 + 1, j0:j1 + 1]
                          - T[i0:i1 + 1, k0:k1 + 1] @ F[k0:k1 + 1, j0:j1 + 1])

                # Sylvester: T_ii X − X T_jj = R
                F[i0:i1 + 1, j0:j1 + 1] = sla.solve_sylvester(
                    T[i0:i1 + 1, i0:i1 + 1],
                    -T[j0:j1 + 1, j0:j1 + 1],
                    R,
                )

        return Q @ F @ Q.conj().T

    def _block_ml(self, block: np.ndarray) -> np.ndarray:
        """
        E^γ_{α,β}(block) for a small square block.

        Uses Hermite interpolation around the block mean:
            F = Σ_{k=0}^{m-1} f^(k)(c)/k! · N^k,   N = block − cI
        """
        n = block.shape[0]
        if n == 1:
            return np.array([[self._scalar_ml(block[0, 0])]], dtype=complex)

        # Fast path: diagonalizable
        try:
            w, V = np.linalg.eig(block)
            if np.linalg.cond(V) < 1e10:
                f_w = np.array(
                    [self._scalar_ml(wi) for wi in w], dtype=complex,
                )
                return V @ np.diag(f_w) @ np.linalg.inv(V)
        except np.linalg.LinAlgError:
            pass

        # Hermite interpolation for defective blocks
        c = np.mean(np.diag(block))
        N = block - c * np.eye(n, dtype=complex)
        result = np.zeros((n, n), dtype=complex)
        for k in range(n):
            result += (
                self._scalar_ml_deriv_k(c, k)
                * np.linalg.matrix_power(N, k)
            )
        return result

    def _scalar_ml_deriv_k(self, c: complex, k: int) -> complex:
        """f^(k)(c)/k! where f = E^γ_{α,β}, via mpmath.diff."""
        import mpmath as _mp
        with _mp.workdps(30):
            c_mp = _mp.mpc(c)

            def f(z):
                return self._mp_series_at(
                    z, self.alpha, self.beta, self.gamma,
                )

            if k == 0:
                return complex(f(c_mp))
            d = _mp.diff(f, c_mp, k)
            return complex(d) / math.factorial(k)

    def _scalar_ml_complex_real(self, x: float, y: float) -> float:
        """Wrapper for scipy.differentiate (real argument only)."""
        return self._scalar_ml(complex(x, y)).real

    # ------------------------------------------------------------------
    # Method 3: contour integral (Cauchy)
    # ------------------------------------------------------------------
    def _via_contour(self, A: np.ndarray) -> np.ndarray:
        """
        Cauchy integral: f(A) = (1/2πi) ∮_C f(z)(zI − A)⁻¹ dz.

        Uses:
        * circular contour with radius = 3·(||A−cI||_2 + 0.5)
        * 192 Gauss-Legendre nodes (dense enough for machine eps)
        * high-precision f(z) via mpmath at every node
        """
        n = A.shape[0]
        if n == 1:
            return np.array([[self._scalar_ml(A[0, 0])]], dtype=complex)

        center = np.trace(A) / n
        eigs = np.linalg.eigvals(A - center * np.eye(n))
        radius = 3.0 * (float(np.max(np.abs(eigs))) + 0.5)

        n_quad = 192
        nodes, weights = np.polynomial.legendre.leggauss(n_quad)
        theta = np.pi * (nodes + 1.0)
        w = np.pi * weights
        z_pts = center + radius * np.exp(1j * theta)
        dz_dtheta = 1j * radius * np.exp(1j * theta)

        acc = np.zeros((n, n), dtype=complex)
        eye = np.eye(n, dtype=complex)
        
        # İntegrand büyüme kontrolü için
        max_fz = 0.0

        for z, wz, dzi in zip(z_pts, w, dz_dtheta):
            fz = self._scalar_ml(complex(z))
            if not np.isfinite(fz):
                raise MittagLefflerError(
                    f"Contour: non-finite f(z) at z={z:.3e}"
                )
            abs_fz = abs(fz)
            if abs_fz > max_fz:
                max_fz = abs_fz
                
            # İntegrand çok büyürse (Stokes patlaması), integral kararsızlaşır.
            if abs_fz > 1e15:
                warnings.warn(
                    f"Contour: |f(z)|={abs_fz:.2e} extremely large at z={z:.3e}. "
                    "Integral may be numerically unstable.",
                    RuntimeWarning
                )
                
            inv = np.linalg.inv(z * eye - A)
            acc += wz * fz * inv * dzi

        return acc / (2j * np.pi)


# ============================================================================
# Fractional Schrödinger solver
# ============================================================================
def solve_fractional_schrodinger(
    H: ArrayLike,
    psi0: ArrayLike,
    t: float,
    *,
    alpha: float = 1.0,
    hbar: float = 1.0,
    method: str = "schur",
    tolerance: float = 1e-13,
) -> NDArray[np.complex128]:
    r"""
    Solve the (time-)fractional Schrödinger equation:

        (iħ)^α ∂_t^α ψ = H ψ,   ψ(0) = ψ₀

    whose solution is

        ψ(t) = E_{α,1}(−(iħ)⁻ᵅ H t^α) ψ₀.

    For α = 1, this reduces to the standard Schrödinger equation:

        ψ(t) = e^{−iHt/ħ} ψ₀.
    """
    H_arr = np.asarray(H, dtype=np.complex128)
    if H_arr.ndim != 2 or H_arr.shape[0] != H_arr.shape[1]:
        raise MittagLefflerError("H must be a square matrix.")
    psi0_arr = np.asarray(psi0, dtype=np.complex128).ravel()
    if psi0_arr.shape[0] != H_arr.shape[0]:
        raise MittagLefflerError(
            f"psi0 length {psi0_arr.size} ≠ H size {H_arr.shape[0]}"
        )

    # Matrix argument: −(iħ)⁻ᵅ H t^α
    i_hbar_alpha = (1j * hbar) ** alpha
    A = (H_arr * t ** alpha) / i_hbar_alpha

    ml = MittagLefflerMatrix(
        alpha=alpha, beta=1.0, method=method, tolerance=tolerance,
    )
    U = ml(A)
    return U @ psi0_arr


def solve_fractional_schrodinger_stepping(
    H: ArrayLike,
    psi0: ArrayLike,
    t: float,
    *,
    n_steps: int = 100,
    alpha: float = 1.0,
    hbar: float = 1.0,
    method: str = "schur",
    tolerance: float = 1e-13,
    return_history: bool = False,
) -> NDArray[np.complex128] | tuple[NDArray[np.complex128], NDArray[np.float64]]:
    r"""
    Solve fractional Schrödinger using time-stepping to avoid large spectral radius issues.

    Splits total time `t` into `n_steps` smaller intervals `dt = t / n_steps`.
    At each step, applies the fractional evolution operator E_{α,1}(A(dt)).
    """
    dt = t / n_steps
    psi = np.asarray(psi0, dtype=np.complex128).ravel()
    
    norms = []
    if return_history:
        norms.append(float(np.linalg.norm(psi)))

    for _ in range(n_steps):
        psi = solve_fractional_schrodinger(
            H, psi, dt,
            alpha=alpha, hbar=hbar, method=method, tolerance=tolerance,
        )
        if return_history:
            norms.append(float(np.linalg.norm(psi)))

    if return_history:
        return psi, np.array(norms, dtype=np.float64)
    
    return psi


# ============================================================================
# Export
# ============================================================================
__all__ = [
    "MittagLefflerMatrix", 
    "solve_fractional_schrodinger",
    "solve_fractional_schrodinger_stepping",
]
