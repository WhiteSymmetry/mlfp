# SPDX-License-Identifier: MIT
r"""
Fractional Bogoliubov-de Gennes (BdG) dynamics.

Standard BdG Hamiltonian (Nambu basis):

    H_BdG = [[H_0,      Δ   ],
             [Δ†,     -H_0^T]]

Fractional evolution:

    (iħ)^α ∂_t^α Ψ = H_BdG Ψ
    Ψ(t) = E_{α,1}(H_BdG · t^α / (iħ)^α) Ψ_0

For α=1: Ψ(t) = exp(-iH_BdG t/ħ) Ψ_0   (classical BdG)

Includes Kitaev-chain helper for quick 1D topological-superconductor
experiments.
"""

from __future__ import annotations

import warnings
import numpy as np
import scipy.linalg as sla
from numpy.typing import ArrayLike, NDArray

from mlfp.mlfp import MittagLefflerError
from mlfp.mlfp_matrix import MittagLefflerMatrix


__all__ = [
    "build_bdg_hamiltonian",
    "kitaev_chain",
    "solve_fractional_bdg",
    "solve_fractional_bdg_stepping",
    "bdg_spectrum",
    "find_majorana_modes",
    "majorana_localization",
]

# mlfp'nin karmaşık düzlemdeki asimptotik hatalarına karşı güvenli spektral yarıçap limiti
SAFE_SPECTRAL_RADIUS = 15.0


# ============================================================================
# BdG Hamiltonian construction
# ============================================================================
def build_bdg_hamiltonian(
    H_0: ArrayLike,
    Delta: ArrayLike | float,
) -> NDArray[np.complex128]:
    """
    Construct the 2N×2N Bogoliubov-de Gennes Hamiltonian.

    Parameters
    ----------
    H_0 : ndarray, shape (N, N), Hermitian
        Normal-state Hamiltonian.
    Delta : ndarray (N,N) or scalar
        Superconducting pairing matrix. Scalar → Δ·I (onsite s-wave).

    Returns
    -------
    H_BdG : ndarray, shape (2N, 2N), complex128

    Notes
    -----
    Nambu spinor ordering: Ψ = (c_↑, c_↓, c_↓†, -c_↑†)^T.

    For p-wave pairing (Kitaev chain) pass an **antisymmetric** Delta:
    Δ[i,i+1] = +Δ₀, Δ[i+1,i] = -Δ₀.
    """
    H_0_arr = np.asarray(H_0, dtype=np.complex128)
    if H_0_arr.ndim != 2 or H_0_arr.shape[0] != H_0_arr.shape[1]:
        raise MittagLefflerError("H_0 must be a square matrix.")
    N = H_0_arr.shape[0]

    if np.ndim(Delta) == 0:
        Delta_arr = complex(Delta) * np.eye(N, dtype=np.complex128)
    else:
        Delta_arr = np.asarray(Delta, dtype=np.complex128)
        if Delta_arr.shape != (N, N):
            raise MittagLefflerError(
                f"Delta must be scalar or ({N},{N}); got {Delta_arr.shape}"
            )

    H_BdG = np.zeros((2 * N, 2 * N), dtype=np.complex128)
    H_BdG[:N, :N] = H_0_arr
    H_BdG[N:, N:] = -H_0_arr.T.conj()
    H_BdG[:N, N:] = Delta_arr
    H_BdG[N:, :N] = Delta_arr.T.conj()
    return H_BdG


# ============================================================================
# Kitaev-chain helper
# ============================================================================
def kitaev_chain(
    N: int,
    *,
    t: float = 1.0,
    mu: float = 0.0,
    Delta_0: float = 0.5,
) -> tuple[NDArray[np.complex128], NDArray[np.complex128]]:
    r"""
    1D Kitaev chain: N sites, hopping t, chemical potential μ,
    p-wave pairing Δ₀.

    H_0[i,i]   = -μ
    H_0[i,i±1] = -t
    Δ[i,i+1]   = +Δ₀,   Δ[i+1,i] = -Δ₀  (antisymmetric p-wave)

    Topological phase when |μ| < 2|t| → 2 Majorana zero modes at ends.

    Returns
    -------
    H_0 : ndarray (N, N), complex
    Delta : ndarray (N, N), complex
    """
    H_0 = np.zeros((N, N), dtype=np.complex128)
    for i in range(N):
        H_0[i, i] = -mu
    for i in range(N - 1):
        H_0[i, i + 1] = -t
        H_0[i + 1, i] = -t

    Delta = np.zeros((N, N), dtype=np.complex128)
    for i in range(N - 1):
        Delta[i, i + 1] = +Delta_0
        Delta[i + 1, i] = -Delta_0
    return H_0, Delta


# ============================================================================
# Fractional BdG evolution
# ============================================================================
def solve_fractional_bdg(
    H_0: ArrayLike,
    Delta: ArrayLike | float,
    psi0: ArrayLike,
    t: float,
    *,
    alpha: float = 1.0,
    hbar: float = 1.0,
    method: str = "schur",
    tolerance: float = 1e-13,
    return_norm: bool = False,
) -> NDArray[np.complex128] | tuple[NDArray[np.complex128], float]:
    r"""
    Solve (iħ)^α ∂_t^α Ψ = H_BdG Ψ, Ψ(0) = Ψ₀.

    Ψ(t) = E_{α,1}(H_BdG · t^α / (iħ)^α) Ψ₀

    For α=1 → classical BdG.

    Parameters
    ----------
    H_0, Delta : BdG inputs
    psi0 : ndarray, shape (2N,)
    t : float
    alpha : float, default 1.0
    hbar : float, default 1.0
    method : {"auto", "eigen", "schur", "contour"}
    tolerance : float
    return_norm : bool, default False
        If True, returns (Psi_t, ||Psi_t||) instead of just Psi_t.

    Returns
    -------
    Psi_t : ndarray, shape (2N,), complex128
    norm_t : float (only if return_norm=True)

    Notes
    -----
    For α≠1 the evolution is NOT unitary (Naber 2004); the norm
    ``||Ψ(t)||`` is bounded but not preserved.
    """
    H_BdG = build_bdg_hamiltonian(H_0, Delta)
    psi0_arr = np.asarray(psi0, dtype=np.complex128).ravel()

    if psi0_arr.shape[0] != H_BdG.shape[0]:
        raise MittagLefflerError(
            f"psi0 length {psi0_arr.size} ≠ 2N = {H_BdG.shape[0]}"
        )

    # A = H_BdG · t^α / (iħ)^α     (α=1: A = −iH_BdG t/ħ)
    i_hbar_alpha = (1j * hbar) ** alpha
    A = H_BdG * (t ** alpha) / i_hbar_alpha

    # SPEKTRAL YARICAP GÜVENLİK KONTROLÜ
    # mlfp'nin karmaşık düzlemde büyük |z| değerlerinde (özellikle sanal eksen ve Stokes sınırlarında)
    # asimptotik açılım hataları üretebileceği bilinmektedir.
    rho_A = float(np.max(np.abs(np.linalg.eigvals(A))))
    if rho_A > SAFE_SPECTRAL_RADIUS:
        warnings.warn(
            f"Spectral radius ρ(A)={rho_A:.2f} exceeds safe limit {SAFE_SPECTRAL_RADIUS}. "
            f"mlfp may produce unphysical blow-ups in the complex plane for large t. "
            f"Consider using solve_fractional_bdg_stepping() with smaller time steps.",
            RuntimeWarning
        )

    ml = MittagLefflerMatrix(
        alpha=alpha, beta=1.0, method=method, tolerance=tolerance,
    )
    psi_t = ml(A) @ psi0_arr

    if return_norm:
        norm_t = float(np.linalg.norm(psi_t))
        return psi_t, norm_t
    
    return psi_t


# ============================================================================
# Fractional BdG evolution with time-stepping (product formula)
# ============================================================================
def solve_fractional_bdg_stepping(
    H_0: ArrayLike,
    Delta: ArrayLike | float,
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
    Solve fractional BdG using time-stepping to avoid large spectral radius issues.

    Splits total time `t` into `n_steps` smaller intervals `dt = t / n_steps`.
    At each step, applies the fractional evolution operator E_{α,1}(A(dt)).
    
    Note: For α≠1, the exact semigroup property E_α(A(t1+t2)) = E_α(A t1)E_α(A t2)
    does NOT hold. However, for small dt this product formula provides a numerically
    stable approximation that avoids unphysical blow-ups.

    Parameters
    ----------
    H_0, Delta : BdG inputs
    psi0 : ndarray, shape (2N,)
    t : float (total time)
    n_steps : int, default 100
    alpha : float, default 1.0
    hbar : float, default 1.0
    method : str
    tolerance : float
    return_history : bool, default False
        If True, returns (Psi_final, norm_history) where norm_history has shape (n_steps+1,).

    Returns
    -------
    Psi_final : ndarray, shape (2N,), complex128
    norm_history : ndarray, shape (n_steps+1,), float64 (only if return_history=True)
    """
    dt = t / n_steps
    psi = np.asarray(psi0, dtype=np.complex128).ravel()
    
    norms = []
    if return_history:
        norms.append(float(np.linalg.norm(psi)))

    for _ in range(n_steps):
        # Her adımda rho(A) küçük kalacağı için mlfp çökmez
        psi = solve_fractional_bdg(
            H_0, Delta, psi, dt, 
            alpha=alpha, hbar=hbar, method=method, tolerance=tolerance,
            return_norm=False
        )
        if return_history:
            norms.append(float(np.linalg.norm(psi)))

    if return_history:
        return psi, np.array(norms, dtype=np.float64)
    
    return psi


# ============================================================================
# BdG spectrum
# ============================================================================
def bdg_spectrum(
    H_0: ArrayLike,
    Delta: ArrayLike | float,
    *,
    tol: float = 1e-8,
) -> dict:
    """
    Compute the BdG eigenvalue spectrum and classify zero modes.
    """
    H_BdG = build_bdg_hamiltonian(H_0, Delta)
    eigs = np.sort_complex(np.linalg.eigvals(H_BdG))
    abs_eigs = np.abs(eigs)

    zero_mask = abs_eigs < tol
    n_zero = int(zero_mask.sum())
    gap = float(abs_eigs.min()) if abs_eigs.size else 0.0

    return {
        "eigenvalues": eigs,
        "gap": gap,
        "n_zero_modes": n_zero,
        "zero_modes": eigs[zero_mask],
        "has_gap": gap > tol,
    }


# ============================================================================
# Majorana detection
# ============================================================================
def find_majorana_modes(
    H_0: ArrayLike,
    Delta: ArrayLike | float,
    *,
    tol: float = 1e-8,
) -> dict:
    """
    Identify Majorana zero modes: |E| < tol and particle-hole
    self-conjugacy.

    Returns
    -------
    dict with keys:
      n_majorana      : int (each Majorana = 1 pair in Nambu, so n_zero/2)
      n_valid_majorana: int (robust count based on PHS overlap > 0.9)
      energies        : ndarray of zero-eigenvalues
      wavefunctions   : ndarray (n_zero, 2N) row-wise eigenvectors
      localizations   : ndarray of inverse participation ratios
      phs_overlaps    : ndarray of particle-hole symmetry overlaps |<ψ|C|ψ>|
      is_topological  : bool
    """
    H_BdG = build_bdg_hamiltonian(H_0, Delta)
    N = H_BdG.shape[0] // 2

    eigs, vecs = np.linalg.eig(H_BdG)
    idx = np.argsort(np.abs(eigs))
    eigs = eigs[idx]
    vecs = vecs[:, idx]

    zero_mask = np.abs(eigs) < tol
    n_zero = int(zero_mask.sum())

    if n_zero == 0:
        return {
            "n_majorana": 0,
            "n_valid_majorana": 0,
            "energies": np.array([], dtype=complex),
            "wavefunctions": np.zeros((0, 2 * N), dtype=complex),
            "localizations": np.array([]),
            "phs_overlaps": np.array([]),
            "is_topological": False,
        }

    zero_eigs = eigs[zero_mask]
    zero_vecs = vecs[:, zero_mask].T

    ipr = []
    phs_overlaps = []
    
    # Particle-hole operator for BdG: C = τ_x K, where τ_x = [[0, I], [I, 0]]
    # C|ψ> = [ψ_2^*, ψ_1^*]^T  (ψ_1 is particle part, ψ_2 is hole part)
    for psi in zero_vecs:
        # Normalization
        psi_norm = psi / np.linalg.norm(psi)
        
        # Inverse Participation Ratio (IPR)
        rho = np.abs(psi_norm) ** 2
        ipr.append(float((rho ** 2).sum()))
        
        # Particle-Hole Symmetry (PHS) overlap
        # C|ψ> = [ψ[N:]^*, ψ[:N]^*]
        psi_1 = psi_norm[:N]
        psi_2 = psi_norm[N:]
        c_psi = np.concatenate((psi_2.conj(), psi_1.conj()))
        
        # Overlap |<ψ|C|ψ>|
        overlap = float(np.abs(np.vdot(psi_norm, c_psi)))
        phs_overlaps.append(overlap)

    ipr = np.array(ipr)
    phs_overlaps = np.array(phs_overlaps)

    next_eig = float(np.abs(eigs[n_zero])) if n_zero < len(eigs) else np.inf

    # A true Majorana mode should have PHS overlap close to 1.
    # We count modes with overlap > 0.9 as valid Majoranas.
    n_valid_majorana = int(np.sum(phs_overlaps > 0.9))

    return {
        "n_majorana": n_zero // 2,  # Keep legacy count for backward compatibility
        "n_valid_majorana": n_valid_majorana, # New robust count based on PHS
        "energies": zero_eigs,
        "wavefunctions": zero_vecs,
        "localizations": ipr,
        "phs_overlaps": phs_overlaps,
        "is_topological": (n_valid_majorana >= 2) and (next_eig > 10 * tol),
    }


# ============================================================================
# Spatial localization
# ============================================================================
def majorana_localization(
    H_0: ArrayLike,
    Delta: ArrayLike | float,
    *,
    tol: float = 1e-8,
) -> dict:
    """
    Site-resolved density profile of Majorana modes:
        ρ_i = |u_i|² + |v_i|²,   i = 1..N
    """
    H_BdG = build_bdg_hamiltonian(H_0, Delta)
    N = H_BdG.shape[0] // 2

    modes = find_majorana_modes(H_0, Delta, tol=tol)
    if modes["n_majorana"] == 0:
        return {
            "profiles": np.zeros((0, N)),
            "left_edges": [],
            "right_edges": [],
            "overlap": 0.0,
        }

    profiles = []
    left_edges = []
    right_edges = []
    for k, psi in enumerate(modes["wavefunctions"]):
        psi_norm = psi / np.linalg.norm(psi)
        u = psi_norm[:N]
        v = psi_norm[N:]
        rho = np.abs(u) ** 2 + np.abs(v) ** 2
        rho = rho / rho.sum()
        profiles.append(rho)
        (left_edges if rho[0] > rho[-1] else right_edges).append(k)

    profiles = np.array(profiles)

    if left_edges and right_edges:
        overlap = float(
            np.sqrt(profiles[left_edges[0]])
            @ np.sqrt(profiles[right_edges[0]])
        )
    else:
        overlap = 0.0

    return {
        "profiles": profiles,
        "left_edges": left_edges,
        "right_edges": right_edges,
        "overlap": overlap,
    }
