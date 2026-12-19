#!/usr/bin/env python3
"""Rayleigh Batch Distillation - single-file VS Code version.

Open this file in VS Code, select Python 3.10 or newer, and choose
Run Python File in Terminal. Alternatively: python Rayleigh_Project_Final.py

Full runs verified on Python 3.10.22 and 3.12.16, using different numerical
library versions; the recorded numerical results matched exactly.

All input data are embedded. Installed numerical packages are used as-is.
If packages are missing, the script asks for Y/N permission before installing
them. You can also pass --install-missing to allow installation without a prompt. Calculations use offline data. Outputs and the complete English
mathematical explanation are saved to Rayleigh_Results next to this file.

The model retains the original assignment conditions. Natural gasoline is a
formal liquid-root continuation because the early receiver fails the stable
liquid condition at 15 C. The result files and English notes state this.

Numerical methods: Peng-Robinson EOS, damped multivariable Newton equilibrium,
analytic partial molar volumes and Jacobians, three-interior-stage Gauss
collocation, sixth-order seven-point derivatives, and independent DOP853 checks.
"""


import argparse
import csv
import importlib.util
import json
import os
import platform
import subprocess
import sys
import time
from dataclasses import dataclass
from math import factorial
from pathlib import Path

# Set thread defaults before importing numerical libraries.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")


def _prepare_dependencies():
    """Use installed libraries as-is; ask Y/N before installing missing ones."""
    if sys.version_info < (3, 10):
        raise SystemExit(
            "This script requires Python 3.10 or newer. Select a supported "
            "Python interpreter in VS Code and run the file again."
        )
    required = ("numpy", "scipy", "matplotlib")
    missing = [name for name in required if importlib.util.find_spec(name) is None]
    if not missing:
        return
    command = [sys.executable, "-m", "pip", "install", *missing]
    if __name__ != "__main__":
        raise SystemExit(
            "Missing packages: " + ", ".join(missing)
            + "\nRun this file directly in a terminal to approve installation."
            + "\nInstall command: " + subprocess.list2cmdline(command)
        )
    if "--install-missing" not in sys.argv[1:]:
        print("\n[Setup] Missing packages:", ", ".join(missing), flush=True)
        print("[Setup] Installation needs internet access and permission to install "
              "packages in the selected Python environment.", flush=True)
        print("[Setup] Python interpreter:", sys.executable, flush=True)
        while True:
            try:
                answer = input("Install the missing packages now? (Y/N): ").strip().lower()
            except (EOFError, OSError):
                filename = Path(__file__).name
                raise SystemExit(
                    "No interactive input is available. In VS Code, choose "
                    "Run Python File in Terminal. Alternatively run: python "
                    + filename + " --install-missing"
                )
            except KeyboardInterrupt:
                raise SystemExit("\nInstallation cancelled. No installation was started.")
            if answer in ("y", "yes"):
                break
            if answer in ("n", "no", ""):
                raise SystemExit(
                    "Installation declined. Install the missing packages and run "
                    "the script again.\nInstall command: "
                    + subprocess.list2cmdline(command)
                )
            print("Please type Y for yes or N for no.", flush=True)
    print("[Setup] Installing only missing packages:", ", ".join(missing), flush=True)
    try:
        subprocess.check_call(command)
    except (subprocess.CalledProcessError, OSError) as exc:
        raise SystemExit(
            "Package installation did not finish. Check pip and internet access, "
            "or install the missing packages offline before running again. "
            "Existing packages are not forcibly upgraded by this script."
        ) from exc
    importlib.invalidate_caches()


_prepare_dependencies()

try:
    import numpy as np
    import scipy
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq, minimize
    from scipy.special import logsumexp
except (ImportError, OSError) as exc:
    raise SystemExit(
        "A numerical library is installed but could not be imported. "
        "Check that NumPy, SciPy, and Matplotlib match the selected interpreter: "
        + sys.executable + "\nOriginal import error: " + str(exc)
    ) from exc

if __name__ == "__main__":
    print("[Setup] Python:", platform.python_version(), flush=True)
    print("[Setup] NumPy:", np.__version__, "SciPy:", scipy.__version__,
          "Matplotlib:", matplotlib.__version__, flush=True)








# Offline input records, unchanged from the verified modular project.
EMBEDDED_PROPERTIES = json.loads('{"Propane": {"name": "Propane", "CAS": "74-98-6", "Tc_K": "369.83", "Pc_bar": "42.48", "omega": "0.152", "Tb_K": "231.02", "MW_g_mol": "44.09562", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Propane"}, "Isobutane": {"name": "Isobutane", "CAS": "75-28-5", "Tc_K": "407.85", "Pc_bar": "36.4", "omega": "0.186", "Tb_K": "261.34", "MW_g_mol": "58.1222", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Isobutane"}, "n-Butane": {"name": "n-Butane", "CAS": "106-97-8", "Tc_K": "425.12", "Pc_bar": "37.96", "omega": "0.199", "Tb_K": "272.66", "MW_g_mol": "58.1222", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-butane"}, "Isopentane": {"name": "Isopentane", "CAS": "78-78-4", "Tc_K": "460.39", "Pc_bar": "33.81", "omega": "0.229", "Tb_K": "300.99", "MW_g_mol": "72.14878", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Isopentane"}, "n-Pentane": {"name": "n-Pentane", "CAS": "109-66-0", "Tc_K": "469.7", "Pc_bar": "33.7", "omega": "0.251", "Tb_K": "309.22", "MW_g_mol": "72.14878", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-pentane"}, "n-Hexane": {"name": "n-Hexane", "CAS": "110-54-3", "Tc_K": "507.6", "Pc_bar": "30.25", "omega": "0.297", "Tb_K": "341.88", "MW_g_mol": "86.17536", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-hexane"}, "Cyclohexane": {"name": "Cyclohexane", "CAS": "110-82-7", "Tc_K": "553.5", "Pc_bar": "40.73", "omega": "0.211", "Tb_K": "353.93", "MW_g_mol": "84.15948", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Cyclohexane"}, "n-Heptane": {"name": "n-Heptane", "CAS": "142-82-5", "Tc_K": "540.2", "Pc_bar": "27.4", "omega": "0.35", "Tb_K": "371.57", "MW_g_mol": "100.202", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-heptane"}, "Toluene": {"name": "Toluene", "CAS": "108-88-3", "Tc_K": "591.75", "Pc_bar": "41.08", "omega": "0.264", "Tb_K": "383.79", "MW_g_mol": "92.13843", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Toluene"}, "n-Octane": {"name": "n-Octane", "CAS": "111-65-9", "Tc_K": "568.7", "Pc_bar": "24.9", "omega": "0.397", "Tb_K": "398.82", "MW_g_mol": "114.2285", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-octane"}, "Ethylbenzene": {"name": "Ethylbenzene", "CAS": "100-41-4", "Tc_K": "617.15", "Pc_bar": "36.09", "omega": "0.304", "Tb_K": "409.36", "MW_g_mol": "106.165", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Ethylbenzene"}, "n-Nonane": {"name": "n-Nonane", "CAS": "111-84-2", "Tc_K": "594.6", "Pc_bar": "22.9", "omega": "0.443", "Tb_K": "423.97", "MW_g_mol": "128.2551", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-nonane"}, "n-Decane": {"name": "n-Decane", "CAS": "124-18-5", "Tc_K": "617.7", "Pc_bar": "21.1", "omega": "0.491", "Tb_K": "447.3", "MW_g_mol": "142.2817", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-decane"}, "n-Undecane": {"name": "n-Undecane", "CAS": "1120-21-4", "Tc_K": "639.0", "Pc_bar": "19.8", "omega": "0.538", "Tb_K": "469.08", "MW_g_mol": "156.3083", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-undecane"}, "n-Dodecane": {"name": "n-Dodecane", "CAS": "112-40-3", "Tc_K": "658.0", "Pc_bar": "18.2", "omega": "0.571", "Tb_K": "489.48", "MW_g_mol": "170.3348", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-dodecane"}, "n-Tridecane": {"name": "n-Tridecane", "CAS": "629-50-5", "Tc_K": "675.0", "Pc_bar": "16.8", "omega": "0.61", "Tb_K": "508.63", "MW_g_mol": "184.3614", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-tridecane"}, "n-Tetradecane": {"name": "n-Tetradecane", "CAS": "629-59-4", "Tc_K": "693.0", "Pc_bar": "15.7", "omega": "0.644", "Tb_K": "526.76", "MW_g_mol": "198.388", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-tetradecane"}, "n-Pentadecane": {"name": "n-Pentadecane", "CAS": "629-62-9", "Tc_K": "708.0", "Pc_bar": "14.8", "omega": "0.685", "Tb_K": "543.83", "MW_g_mol": "212.4146", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-pentadecane"}, "n-Hexadecane": {"name": "n-Hexadecane", "CAS": "544-76-3", "Tc_K": "723.0", "Pc_bar": "14.0", "omega": "0.726", "Tb_K": "559.98", "MW_g_mol": "226.4412", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "N-hexadecane"}, "trans-Decalin": {"name": "trans-Decalin", "CAS": "493-02-7", "Tc_K": "687.05", "Pc_bar": "28.371", "omega": "0.253611", "Tb_K": "460.46", "MW_g_mol": "138.2499", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "Trans-decahydronaphthalene"}, "1-Methylnaphthalene": {"name": "1-Methylnaphthalene", "CAS": "90-12-0", "Tc_K": "772.0", "Pc_bar": "36.0", "omega": "0.348", "Tb_K": "517.84", "MW_g_mol": "142.1971", "source": "ChemSep v8.3, chemsep1.xml", "source_name": "1-methylnaphthalene"}}')
EMBEDDED_FEEDS = json.loads('{"natural_gasoline": {"P_bar": 1.01325, "label": "Natural gasoline", "curve_type": "simulated D86-style curve", "mole_percent": {"Isobutane": 4, "n-Butane": 6, "Isopentane": 22, "n-Pentane": 23, "n-Hexane": 19, "Cyclohexane": 5, "n-Heptane": 12, "Toluene": 4, "n-Octane": 5}}, "naphtha": {"P_bar": 1.01325, "label": "Naphtha", "curve_type": "simulated D86-style curve", "mole_percent": {"Isopentane": 5, "n-Pentane": 7, "n-Hexane": 14, "Cyclohexane": 10, "n-Heptane": 18, "Toluene": 14, "n-Octane": 14, "Ethylbenzene": 5, "n-Nonane": 8, "n-Decane": 5}}, "lpg": {"P_bar": 15.0, "label": "LPG", "curve_type": "pressurized analogue", "mole_percent": {"Propane": 55, "Isobutane": 20, "n-Butane": 23, "Isopentane": 2}}, "kerosene": {"P_bar": 1.01325, "label": "Kerosene", "curve_type": "simulated D86-style curve", "mole_percent": {"n-Nonane": 3, "n-Decane": 8, "n-Undecane": 13, "n-Dodecane": 20, "n-Tridecane": 17, "n-Tetradecane": 12, "n-Pentadecane": 7, "n-Hexadecane": 3, "trans-Decalin": 10, "1-Methylnaphthalene": 7}}}')

# ---- Peng-Robinson properties and equilibrium ----
"""Original, non-translated Peng-Robinson EOS, in bar, cm3, mol and kelvin.

The constants 0.45724 and 0.07780 are used consistently everywhere.
All composition derivatives are derivatives of the algebraic extension of the
mixing rules. Physical composition perturbations have zero sum.
"""

RG = 83.1446261815324
TR = 288.15
V0 = 100.0 / 0.95
SQ2 = np.sqrt(2.0)


class NumericalFailure(RuntimeError):
    pass


@dataclass
class Phase:
    Z: float
    v: float
    lnphi: np.ndarray
    # Columns: T, q_1,...,q_n
    jac_lnphi: np.ndarray
    A: float
    B: float
    a: float
    b: float
    s: np.ndarray
    aij: np.ndarray
    ZA: float
    ZB: float
    ZAA: float
    ZAB: float
    ZBB: float
    dpdv: float


@dataclass
class Bubble:
    T: float
    y: np.ndarray
    variables: np.ndarray
    jacobian: np.ndarray
    liquid: Phase
    vapor: Phase
    residual: float
    history: list


class PREOS:
    def __init__(self, records, P):
        self.records = records
        self.names = [r['name'] for r in records]
        self.n = len(records)
        self.P = float(P)
        self.Tc = np.array([float(r['Tc_K']) for r in records])
        self.Pc = np.array([float(r['Pc_bar']) for r in records])
        self.omega = np.array([float(r['omega']) for r in records])
        self.bi = 0.07780 * RG * self.Tc / self.Pc
        self.sqrt_ac = np.sqrt(0.45724 * (RG * self.Tc)**2 / self.Pc)
        self.kappa = 0.37464 + 1.54226*self.omega - 0.26992*self.omega**2
        self.max_equilibrium_residual = 0.0
        self.max_fugacity_difference_bar = 0.0
        self.equilibrium_calls = 0

    def wilson(self, T):
        return self.Pc/self.P * np.exp(5.373*(1+self.omega)*(1-self.Tc/T))

    def phase(self, T, q, branch):
        q = np.asarray(q, dtype=float)
        if T <= 0 or not np.all(np.isfinite(q)) or np.min(q) < 0:
            raise NumericalFailure('Nonphysical phase input')
        u = self.sqrt_ac * (1+self.kappa*(1-np.sqrt(T/self.Tc)))
        ut = -self.sqrt_ac*self.kappa/(2*np.sqrt(T*self.Tc))
        uq, utq = q@u, q@ut
        a, b = uq*uq, q@self.bi
        aij = np.outer(u, u)  # exactly k_ij = 0
        s = u*uq
        A, B = a*self.P/(RG*T)**2, b*self.P/(RG*T)
        roots = np.roots([1., B-1, A-2*B-3*B*B,
                          -A*B+B*B+B**3])
        real = np.sort(roots.real[(np.abs(roots.imag) < 1e-8)
                                  & (roots.real > B)])
        if len(real) == 0:
            raise NumericalFailure('No admissible PR root')
        Z = float(real[0] if branch == 'L' else real[-1])
        for _ in range(2):
            C = ((Z+B-1)*Z + A-2*B-3*B*B)*Z - A*B+B*B+B**3
            CZ = 3*Z*Z-2*(1-B)*Z+A-2*B-3*B*B
            Z -= C/CZ
        CZ = 3*Z*Z-2*(1-B)*Z+A-2*B-3*B*B
        if Z <= B or abs(CZ) < 1e-14:
            raise NumericalFailure('Invalid/near-multiple PR root')
        CA = Z-B
        CB = Z*Z-(2+6*B)*Z-A+2*B+3*B*B
        ZA, ZB = -CA/CZ, -CB/CZ
        CZZ, CZB = 6*Z-2*(1-B), 2*Z-2-6*B
        ZAA = -(CZZ*ZA*ZA+2*ZA)/CZ
        ZAB = -(CZZ*ZA*ZB+ZB+CZB*ZA-1)/CZ
        ZBB = -(CZZ*ZB*ZB+2*CZB*ZB-6*Z+2+6*B)/CZ
        v = Z*RG*T/self.P
        dpdv = -RG*T/(v-b)**2 + a*(2*v+2*b)/(v*v+2*b*v-b*b)**2
        if dpdv >= 0:
            raise NumericalFailure('Mechanically unstable PR root')

        # Analytic first derivatives with respect to T and composition.
        da = np.r_[2*uq*utq, 2*s]
        db = np.r_[0., self.bi]
        dA = self.P/(RG*T)**2 * da
        dA[0] -= 2*A/T
        dB = self.P/(RG*T) * db
        dB[0] -= B/T
        dZ = ZA*dA + ZB*dB
        ds = np.column_stack((ut*uq+u*utq, aij))
        beta = self.bi/b
        dbeta = -np.outer(beta, db/b)
        delta = 2*s/a
        ddelta = 2*ds/a-np.outer(delta, da/a)
        zp, zm = Z+(1+SQ2)*B, Z+(1-SQ2)*B
        logratio = np.log(zp/zm)
        dlogratio = (dZ+(1+SQ2)*dB)/zp-(dZ+(1-SQ2)*dB)/zm
        H = A/(2*SQ2*B)*logratio
        dH = ((dA-A*dB/B)*logratio+A*dlogratio)/(2*SQ2*B)
        lnphi = beta*(Z-1)-np.log(Z-B)-H*(delta-beta)
        dlnphi = (np.outer(beta, dZ)+(Z-1)*dbeta
                  -(dZ-dB)[None, :]/(Z-B)
                  -np.outer(delta-beta, dH)-H*(ddelta-dbeta))
        return Phase(Z, v, lnphi, dlnphi, A, B, a, b, s, aij,
                     ZA, ZB, ZAA, ZAB, ZBB, dpdv)

    def receiver(self, d, hessian=False):
        N = np.sum(d)
        if N <= 0:
            raise NumericalFailure('Partial molar volumes undefined at empty receiver')
        q = d/N
        p = self.phase(TR, q, 'L')
        aa = 2*(p.s-p.a)
        bb = self.bi-p.b
        K = RG*TR/self.P
        ca, cb = self.P/(RG*TR)**2, self.P/(RG*TR)
        Ha, Hb = K*p.ZA*ca, K*p.ZB*cb
        partial = p.v + Ha*aa + Hb*bb
        if not hessian:
            return N*p.v, partial
        Haa, Hab, Hbb = K*p.ZAA*ca**2, K*p.ZAB*ca*cb, K*p.ZBB*cb**2
        H = (Haa*np.outer(aa, aa)
             +Hab*(np.outer(aa, bb)+np.outer(bb, aa))
             +Hbb*np.outer(bb, bb)
             +2*Ha*(p.aij-p.s[:, None]-p.s[None, :]+p.a))/N
        return N*p.v, partial, H

    def bubble_residual(self, w, x):
        T = np.exp(w[0])
        if not 100 < T < 1200 or np.max(w[1:]) > 10:
            raise NumericalFailure('Bubble trial outside physical bounds')
        eta = np.exp(w[1:])
        S = np.sum(eta)
        y = eta/S
        L, V = self.phase(T, x, 'L'), self.phase(T, y, 'V')
        r = np.r_[np.log(x)+L.lnphi-w[1:]-V.lnphi, S-1]
        J = np.zeros((self.n+1, self.n+1))
        J[:self.n, 0] = (L.jac_lnphi[:, 0]-V.jac_lnphi[:, 0])*T
        Jy = np.diag(y)-np.outer(y, y)
        J[:self.n, 1:] = -np.eye(self.n)-V.jac_lnphi[:, 1:]@Jy
        J[-1, 1:] = eta
        return r, J, L, V, y

    def bubble(self, x, seed=None):
        self.equilibrium_calls += 1
        x = np.asarray(x, dtype=float)
        if np.min(x) <= 0 or abs(np.sum(x)-1) > 1e-10:
            raise NumericalFailure('Bubble calculation requires positive normalized x')
        Tw = brentq(lambda T: x@self.wilson(T)-1, 100., 1200.)
        wilson_seed = np.r_[np.log(Tw), np.log(x*self.wilson(Tw))]
        candidates = [wilson_seed] if seed is None else [np.array(seed), wilson_seed]
        for initial in candidates:
            w = initial.copy()
            history = []
            try:
                for it in range(35):
                    r, J, L, V, y = self.bubble_residual(w, x)
                    err = float(np.max(np.abs(r)))
                    history.append({'iteration': it, 'residual': err,
                                    'T_K': float(np.exp(w[0]))})
                    if err < 3e-12:
                        if V.v <= 1.5*L.v or np.max(np.abs(y-x)) < 1e-6:
                            raise NumericalFailure('Trivial same-phase bubble solution')
                        true_log = np.log(x)+L.lnphi-np.log(y)-V.lnphi
                        actual = float(max(np.max(abs(true_log)),abs(r[-1])))
                        abs_f = float(self.P*np.max(abs(x*np.exp(L.lnphi)-y*np.exp(V.lnphi))))
                        self.max_equilibrium_residual = max(self.max_equilibrium_residual, actual)
                        self.max_fugacity_difference_bar = max(self.max_fugacity_difference_bar, abs_f)
                        return Bubble(np.exp(w[0]), y, w, J, L, V, actual, history)
                    step = np.linalg.solve(J, -r)
                    lam = min(1., 0.12/max(abs(step[0]), 1e-300),
                              3./max(np.max(abs(step[1:])), 1e-300))
                    accepted = False
                    for _ in range(24):
                        try:
                            rt = self.bubble_residual(w+lam*step, x)[0]
                            if np.max(abs(rt)) < (1-1e-4*lam)*err:
                                w += lam*step
                                history[-1]['damping'] = lam
                                accepted = True
                                break
                        except (NumericalFailure, FloatingPointError):
                            pass
                        lam *= 0.5
                    if not accepted:
                        raise NumericalFailure('Bubble Newton line search failed')
            except (NumericalFailure, np.linalg.LinAlgError):
                continue
        raise NumericalFailure('Bubble Newton did not converge to a two-phase solution')

    def bubble_dy_dx(self, bubble, x):
        """Implicit sensitivities; only tangent composition directions are physical."""
        Jx = np.zeros((self.n+1, self.n))
        Jx[:self.n] = np.diag(1/x)+bubble.liquid.jac_lnphi[:, 1:]
        dw_dx = np.linalg.solve(bubble.jacobian, -Jx)
        y = bubble.y
        return (np.diag(y)-np.outer(y, y)) @ dw_dx[1:]

    def stability(self, q, starts='full'):
        """Multi-start TPD search at measurement conditions, both PR branches.

        Numerical evidence of stability, not a mathematical global certificate.
        Returns the minimum TPD found, plus the nontrivial vapor search result.
        """
        q = np.asarray(q)
        ref = self.phase(TR, q, 'L')
        mu = np.log(q)+ref.lnphi
        K = self.wilson(TR)
        seeds = [q, q*K, q/K]
        if starts == 'full':
            seeds += [0.999*np.eye(self.n)[j]+0.001*q for j in range(self.n)]
        best = 0.0
        best_vapor = np.inf
        failures = 0
        for branch in ['L', 'V']:
            for w0 in seeds:
                w0 = w0/w0.sum()
                def fun(logits):
                    a = np.r_[logits, 0.]
                    logw = a-logsumexp(a)
                    w = np.exp(logw)
                    p = self.phase(TR, w, branch)
                    v = logw+p.lnphi-mu
                    tpd = w@v
                    # Gibbs-Duhem makes the fugacity derivative contribution zero.
                    grad = w[:-1]*(v[:-1]-tpd)
                    return tpd, grad
                try:
                    result = minimize(fun, np.log(w0[:-1]/w0[-1]),
                                      jac=True, method='BFGS',
                                      options={'gtol': 2e-9, 'maxiter': 150})
                    value = float(result.fun)
                    best = min(best, value)
                    if branch == 'V':
                        best_vapor = min(best_vapor, value)
                    if not result.success and np.max(abs(result.jac)) > 1e-6:
                        failures += 1
                except (NumericalFailure, FloatingPointError):
                    failures += 1
        return {'min_tpd': best, 'min_vapor_branch_tpd': best_vapor,
                'liquid_v_cm3_mol': ref.v, 'dpdv': ref.dpdv,
                'unconverged_searches': failures}


def load_cases(base=None):
    """Load all four feeds from embedded, offline inputs; no other files needed."""
    cases = {}
    for name, spec in EMBEDDED_FEEDS.items():
        records = [EMBEDDED_PROPERTIES[n] for n in spec['mole_percent']]
        z = np.array(list(spec['mole_percent'].values()), dtype=float)/100
        if abs(z.sum()-1) > 1e-14:
            raise ValueError('Feed does not sum to 100 mole percent')
        cases[name] = (PREOS(records, spec['P_bar']), z, spec)
    return cases


# ---- Gauss integration and slope stencil ----
"""Three-interior-stage Gauss collocation with damped, analytic Newton.

The stage unknowns H[j,i] = (d_stage[j,i]-d_in[i])/m_in[i] are a
diagonal affine reparameterization of the required 3*n receiver inventories.
Pot and receiver inventories are carried separately to avoid subtracting two
almost equal cumulative amounts for nearly exhausted volatile components.
"""


S15 = np.sqrt(15.)
C = np.array([.5-S15/10, .5, .5+S15/10])
A = np.array([[5/36, 2/9-S15/15, 5/36-S15/30],
              [5/36+S15/24, 2/9, 5/36-S15/24],
              [5/36+S15/30, 2/9+S15/15, 5/36]])
B = np.array([5/18, 4/9, 5/18])


@dataclass
class State:
    V: float
    d: np.ndarray
    m: np.ndarray
    bubble: object


class GaussRayleigh:
    def __init__(self, eos, z):
        self.eos, self.z = eos, z
        self.F = V0/eos.phase(TR, z, 'L').v
        self.initial = self.F*z
        self.history = []
        self.newton_records = []
        self.max_outer_residual = 0.
        self.max_volume_error = 0.
        self.max_euler_error = 0.
        self.max_balance_error = 0.
        self.min_stage_pot_fraction = 1.

    def start(self):
        return State(0., np.zeros(self.eos.n), self.initial.copy(),
                     self.eos.bubble(self.z))

    def rhs(self, d, m, seed=None, jacobian=True):
        L = np.sum(m)
        if np.min(m) <= 0 or np.min(d) < 0 or L <= 0:
            raise NumericalFailure('Nonphysical inventory in stage')
        x = m/L
        b = self.eos.bubble(x, seed)
        if jacobian:
            volume, partial, Hess = self.eos.receiver(d, True)
        else:
            volume, partial = self.eos.receiver(d)
        denom = partial@b.y
        if denom <= 0:
            raise NumericalFailure('Nonpositive dV/dN')
        self.max_euler_error = max(self.max_euler_error,
                                  abs(partial@d-volume))
        g = b.y/denom
        if not jacobian:
            return g, b, None
        dx_dd = (x[:, None]-np.eye(self.eos.n))/L
        dy_dd = self.eos.bubble_dy_dx(b, x)@dx_dd
        ddenom = partial@dy_dd+b.y@Hess
        G = dy_dd/denom-np.outer(b.y, ddenom)/denom**2
        return g, b, G

    def step(self, state, dv, tag='main'):
        n, m0, d0 = self.eos.n, state.m, state.d
        if state.V == 0:
            y = state.bubble.y
            g0 = y/self.eos.phase(TR, y, 'L').v
        else:
            g0 = self.rhs(d0, m0, state.bubble.variables, False)[0]
        # Exponential depletion is only an initial guess, not the integrator.
        H = -np.expm1(-np.outer(C*dv, g0/m0))
        H = np.minimum(H, 1-1e-12)
        seeds = [state.bubble.variables.copy() for _ in range(3)]
        seed_x = [state.m/state.m.sum() for _ in range(3)]

        def evaluate(Htrial, want_jac=True):
            if np.min(Htrial) < 0 or np.max(Htrial) >= 1:
                raise NumericalFailure('Stage inventory leaves the physical domain')
            gs, bubbles, Gs = [], [], []
            for k in range(3):
                m = m0*(1-Htrial[k])
                d = d0+m0*Htrial[k]
                x = m/m.sum()
                seed = seeds[k].copy()
                seed[1:] += np.log(x/seed_x[k])
                g, bub, G = self.rhs(d, m, seed, want_jac)
                seeds[k], seed_x[k] = bub.variables.copy(), x.copy()
                gs.append(g); bubbles.append(bub)
                if want_jac:
                    Gs.append(G*m0[None, :]/m0[:, None])
            gs = np.array(gs)
            r = Htrial-dv*(A@gs)/m0
            if not want_jac:
                return r, gs, bubbles, None
            J = np.zeros((3*n, 3*n))
            for j in range(3):
                for k in range(3):
                    J[j*n:(j+1)*n, k*n:(k+1)*n] = -dv*A[j,k]*Gs[k]
                J[j*n:(j+1)*n, j*n:(j+1)*n] += np.eye(n)
            return r, gs, bubbles, J

        conv = []
        for iteration in range(25):
            r, gs, bubbles, J = evaluate(H)
            err = float(np.max(abs(r)))
            conv.append({'iteration': iteration, 'scaled_residual': err})
            if err < 2e-11:
                break
            delta = np.linalg.solve(J, -r.ravel()).reshape(3,n)
            lam = 1.
            neg, pos = delta < 0, delta > 0
            if np.any(neg):
                lam = min(lam, .995*np.min(-H[neg]/delta[neg]))
            if np.any(pos):
                lam = min(lam, .995*np.min((1-H[pos])/delta[pos]))
            accepted = False
            for _ in range(22):
                try:
                    rt = evaluate(H+lam*delta, False)[0]
                    if np.max(abs(rt)) < (1-1e-4*lam)*err:
                        H += lam*delta
                        conv[-1]['damping'] = float(lam)
                        accepted = True
                        break
                except (NumericalFailure, np.linalg.LinAlgError):
                    pass
                lam *= .5
            if not accepted:
                raise NumericalFailure(f'Outer Newton line search failed at V={state.V}, dv={dv}, residual={err}')
        else:
            raise NumericalFailure(f'Outer Newton failed at V={state.V}, dv={dv}')
        self.max_outer_residual = max(self.max_outer_residual, err)
        withdraw = dv*(B@gs)
        m1, d1 = m0-withdraw, d0+withdraw
        if np.min(m1) <= 0:
            bad = self.eos.names[int(np.argmin(m1/m0))]
            raise NumericalFailure(f'Gauss endpoint violates positivity: {bad}, V={state.V}, dv={dv}, min_ratio={min(m1/m0)}')
        x1 = m1/m1.sum()
        seed = bubbles[-1].variables.copy()
        xlast = m0*(1-H[-1]); xlast /= xlast.sum()
        seed[1:] += np.log(x1/xlast)
        b1 = self.eos.bubble(x1, seed)
        V1 = state.V+dv
        ve = self.eos.receiver(d1)[0]-V1
        self.max_volume_error = max(self.max_volume_error, abs(ve))
        self.max_balance_error = max(self.max_balance_error,
                                    float(np.max(abs(m1+d1-self.initial))))
        self.min_stage_pot_fraction = min(self.min_stage_pot_fraction, float(np.min(1-H)))
        self.newton_records.append({'V_in': state.V, 'dv': dv, 'tag': tag,
                                    'history': conv,
                                    'stage_receiver_mol': (d0[None, :]+m0[None, :]*H).tolist()})
        return State(V1, d1, m1, b1)

    def integrate(self, nsteps, verbose=True):
        states = [self.start()]
        dv = 100./nsteps
        for j in range(nsteps):
            states.append(self.step(states[-1], dv))
            if verbose and ((j+1)%25 == 0 or j+1 == nsteps):
                b = states[-1].bubble
                print(f'  {j+1}/{nsteps}: R={.95*states[-1].V:.3f}%, T={b.T-273.15:.6f} C, min(x)={min(states[-1].m/states[-1].m.sum()):.3g}', flush=True)
        return states

    def sample(self, states, recovery):
        V = V0*recovery/100
        volumes = np.array([s.V for s in states])
        j = int(np.searchsorted(volumes, V, side='right')-1)
        if j < 0 or V > volumes[-1]+1e-10:
            raise ValueError('Requested recovery lies outside the computed curve')
        if abs(V-volumes[j]) < 1e-10:
            return states[j]
        return self.step(states[j], V-volumes[j], tag='sample')


def slope7(temperatures, h):
    w = np.array([-1, 9, -45, 0, 45, -9, 1], dtype=float)/(60*h)
    return float(w@temperatures)


# ---- Independent numerical verification ----
"""Independent numerical checks of analytic derivatives and a reference IVP.

The production integrator is Gauss collocation. DOP853 is used only as an
independent verification, in the different coordinate t = ln(F/L).
"""



def check_schemes():

    assert np.max(abs(A@np.ones(3)-C)) < 1e-14
    assert np.max(abs(B[:,None]*A+B[None,:]*A.T-np.outer(B,B))) < 1e-14
    for k in range(6):
        assert abs(B@(C**k)-1/(k+1)) < 1e-14
    weights=np.array([-1,9,-45,0,45,-9,1])/60
    nodes=np.arange(-3,4,dtype=float)
    moments=[float(weights@nodes**k) for k in range(8)]
    for k in range(7):
        assert abs(moments[k]-(1. if k==1 else 0.)) < 1e-13
    assert abs(moments[7]/factorial(7)-1/140) < 1e-14
    return {'gauss_nodes':C.tolist(),'gauss_A':A.tolist(),'gauss_b':B.tolist(),
            'seven_point_weights_h1':weights.tolist(),'stencil_moments_0_to_7':moments,
            'leading_derivative_error_coefficient':moments[7]/factorial(7)}


def relative_error(a, b):
    return float(np.max(abs(a-b))/max(1., np.max(abs(a)), np.max(abs(b))))


def check_properties(eos, z):
    b = eos.bubble(z)
    n = eos.n
    result = {'initial_bubble_C': float(b.T-273.15),
              'initial_bubble_residual': b.residual,
              'bubble_newton_history': b.history}
    p = eos.phase(b.T, z, 'L')
    hT, hq = 1e-3, 1e-5
    fdT = (eos.phase(b.T+hT,z,'L').lnphi
           -eos.phase(b.T-hT,z,'L').lnphi)/(2*hT)
    result['phi_T_derivative_relerror'] = relative_error(fdT, p.jac_lnphi[:,0])
    tangent = np.eye(n)[:,:-1]-np.eye(n)[:,[-1]]
    fdq = np.column_stack([
        (eos.phase(b.T,z+hq*tangent[:,j],'L').lnphi
         -eos.phase(b.T,z-hq*tangent[:,j],'L').lnphi)/(2*hq)
        for j in range(n-1)])
    result['phi_composition_derivative_relerror'] = relative_error(fdq,p.jac_lnphi[:,1:]@tangent)
    w = b.variables
    eps = 1e-6
    fdJ = np.column_stack([
        (eos.bubble_residual(w+eps*np.eye(n+1)[j],z)[0]
         -eos.bubble_residual(w-eps*np.eye(n+1)[j],z)[0])/(2*eps)
        for j in range(n+1)])
    result['bubble_jacobian_relerror'] = relative_error(fdJ,b.jacobian)
    dydx = eos.bubble_dy_dx(b,z)
    fdy = np.column_stack([
        (eos.bubble(z+hq*tangent[:,j],w).y
         -eos.bubble(z-hq*tangent[:,j],w).y)/(2*hq)
        for j in range(n-1)])
    result['bubble_sensitivity_relerror'] = relative_error(fdy,dydx@tangent)
    V, pv, Hess = eos.receiver(z,True)  # one mole, specified composition
    result['euler_volume_abs_cm3'] = float(abs(pv@z-V))
    result['volume_hessian_symmetry_abs'] = float(np.max(abs(Hess-Hess.T)))
    result['volume_hessian_homogeneity_abs'] = float(np.max(abs(Hess@z)))
    fdchecks=[]
    for eps in [1e-3,3e-4,1e-4,3e-5,1e-5]:
        fd = np.array([
            (eos.receiver(z+eps*np.eye(n)[j])[0]
             -eos.receiver(z-eps*np.eye(n)[j])[0])/(2*eps)
            for j in range(n)])
        fdH = np.column_stack([
            (eos.receiver(z+eps*np.eye(n)[j])[1]
             -eos.receiver(z-eps*np.eye(n)[j])[1])/(2*eps)
            for j in range(n)])
        fdchecks.append({'epsilon_mol':eps,
                         'partial_volume_relerror':relative_error(fd,pv),
                         'volume_hessian_relerror':relative_error(fdH,Hess)})
    result['volume_finite_difference_convergence'] = fdchecks
    assert result['phi_T_derivative_relerror'] < 1e-7
    assert result['phi_composition_derivative_relerror'] < 1e-7
    assert result['bubble_jacobian_relerror'] < 1e-7
    assert result['bubble_sensitivity_relerror'] < 1e-7
    assert result['euler_volume_abs_cm3'] < 1e-9
    assert min(r['partial_volume_relerror'] for r in fdchecks) < 1e-8
    assert min(r['volume_hessian_relerror'] for r in fdchecks) < 1e-7
    return result


def check_rhs(sim, state):
    eos = sim.eos
    g, b, J = sim.rhs(state.d,state.m,state.bubble.variables)
    scale = state.m
    exact = J*scale[None,:]/scale[:,None]
    eps = 1e-4
    columns=[]
    for j in range(eos.n):
        delta = eps*scale[j]*np.eye(eos.n)[j]
        gp = sim.rhs(state.d+delta,state.m-delta,b.variables,False)[0]
        gm = sim.rhs(state.d-delta,state.m+delta,b.variables,False)[0]
        columns.append((gp-gm)/(2*eps)/scale)
    approx=np.column_stack(columns)
    err = relative_error(exact,approx)
    assert err < 2e-6, err
    return {'R_percent': .95*state.V, 'scaled_rhs_jacobian_relerror': err}


def independent_reference(eos,z,rtol=2e-12,atol=2e-13):
    F=V0/eos.phase(TR,z,'L').v
    initial=F*z
    def rhs(t,logm):
        m=np.exp(logm);x=m/m.sum()
        b=eos.bubble(x)  # fresh Wilson seed, independent of production caching
        return -b.y/x
    def event(t,logm):
        if t == 0:
            return -100.
        m=np.exp(logm);d=initial-m
        if np.sum(d) <= 0:
            return -100.
        return eos.receiver(d)[0]-100.
    event.terminal=True
    event.direction=1
    sol=solve_ivp(rhs,(0.,5.),np.log(initial),method='DOP853',
                  events=event,rtol=rtol,atol=atol,max_step=.08,
                  dense_output=True)
    if not sol.success or len(sol.t_events[0])!=1:
        raise NumericalFailure('Independent reference failed')
    logm=sol.y_events[0][0];m=np.exp(logm);d=initial-m;x=m/m.sum()
    b=eos.bubble(x)
    return {'T_C':float(b.T-273.15),'x':x.tolist(),'L_mol':float(m.sum()),
            'achieved_receiver_cm3':float(eos.receiver(d)[0]),
            'coordinate_t':float(sol.t_events[0][0]),
            'log_pot_amount_invariant_error':float(abs(np.log(F/m.sum())-sol.t_events[0][0])),
            'rhs_calls':sol.nfev,'rtol':rtol,'atol':atol}


# ---- Additional trajectory composition sensitivities ----
"""Supplemental composition derivatives; all recovery derivatives are retained.

These are trajectory derivatives along batch distillation, not unconstrained
partial derivatives obtained by holding every other mole fraction fixed.
"""



CENTERS = [10., 30., 50., 70., 85.]
INTERVALS = [1., .5]


def composition_sensitivity_for_grid(sim, sampled, feed, nsteps):
    eos = sim.eos
    output = []
    for recovery in CENTERS:
        state = sampled[recovery]
        L = state.m.sum()
        x = state.m/L
        bubble = state.bubble
        _, partial = eos.receiver(state.d)
        D = partial@bubble.y
        dx_dR_implicit = (V0/100)*(x-bubble.y)/(L*D)
        Jx = np.zeros((eos.n+1, eos.n))
        Jx[:eos.n] = np.diag(1/x)+bubble.liquid.jac_lnphi[:, 1:]
        dw_dx = np.linalg.solve(bubble.jacobian, -Jx)
        dT_dR_implicit = float(bubble.T*dw_dx[0]@dx_dR_implicit)
        for h in INTERVALS:
            stencil = [sampled[round(recovery+k*h, 8)] for k in range(-3, 4)]
            X = np.array([s.m/s.m.sum() for s in stencil])
            temperatures = np.array([s.bubble.T-273.15 for s in stencil])
            dT_dR = slope7(temperatures, h)
            weights = np.array([-1, 9, -45, 0, 45, -9, 1])/(60*h)
            dx_dR = weights@X
            for i, component in enumerate(eos.names):
                # This is a conservative conditioning flag, not a rigorous
                # bound on integration or finite-difference truncation error.
                threshold = float(max(1e-12, 256*np.finfo(float).eps*(abs(weights)@abs(X[:, i]))))
                resolved = bool(abs(dx_dR[i]) > threshold and
                                abs(dx_dR_implicit[i]) > threshold)
                sensitivity = float(dT_dR/dx_dR[i]) if resolved else None
                analytic = float(dT_dR_implicit/dx_dR_implicit[i]) if resolved else None
                output.append({
                    'feed': feed, 'nsteps': nsteps, 'R_percent': recovery,
                    'h_percentage_points': h, 'component': component,
                    'x_pot': float(x[i]), 'y_vapor': float(bubble.y[i]),
                    'T_C': float(bubble.T-273.15),
                    'dT_dR_C_per_percentage_point': dT_dR,
                    'dx_dR_fraction_per_percentage_point': float(dx_dR[i]),
                    'dT_dx_C_per_mole_fraction': sensitivity,
                    'dT_dmolpercent_C_per_mol_percent': None if sensitivity is None else sensitivity/100,
                    'implicit_dT_dR_C_per_percentage_point': dT_dR_implicit,
                    'implicit_dx_dR_fraction_per_percentage_point': float(dx_dR_implicit[i]),
                    'implicit_dT_dx_C_per_mole_fraction': analytic,
                    'abs_difference_from_implicit': None if sensitivity is None else abs(sensitivity-analytic),
                    'relative_difference_from_implicit': None if sensitivity is None else abs(sensitivity-analytic)/max(abs(analytic),1e-300),
                    'dx_dR_resolution_threshold': threshold,
                    'status': 'resolved' if resolved else 'near_stationary_or_below_numerical_resolution',
                    'physical_case_status': 'formal_liquid_root_continuation' if feed=='natural_gasoline' else 'assigned_model'
                })
    return output


def sensitivity_refinement(rows):
    key = lambda r: (r['feed'], r['R_percent'], r['h_percentage_points'], r['component'])
    coarse = {key(r): r for r in rows if r['nsteps']==100}
    output=[]
    for r in rows:
        if r['nsteps']!=200: continue
        c=coarse[key(r)]
        a,b=c['dT_dx_C_per_mole_fraction'],r['dT_dx_C_per_mole_fraction']
        valid=a is not None and b is not None
        output.append({'feed':r['feed'],'R_percent':r['R_percent'],
                       'h_percentage_points':r['h_percentage_points'],'component':r['component'],
                       'dT_dx_100':a,'dT_dx_200':b,
                       'change_200_minus_100':None if not valid else b-a,
                       'relative_grid_change':None if not valid else abs(b-a)/max(abs(b),1e-300),
                       'status':'resolved' if valid else 'unresolved'})
    return output


def make_sensitivity_plots(allruns, rows, out):
    fig,axes=plt.subplots(2,2,figsize=(12,9),layout='constrained')
    for ax,(name,data) in zip(axes.ravel(),allruns.items()):
        selected=[r for r in rows if r['feed']==name and r['nsteps']==200
                  and r['h_percentage_points']==.5]
        for component in data['spec']['mole_percent']:
            ss=[r for r in selected if r['component']==component and r['status']=='resolved']
            ax.plot([r['R_percent'] for r in ss],
                    [r['dT_dx_C_per_mole_fraction'] for r in ss], 'o',ms=3,label=component)
        title=data['spec']['label']+(' (formal liquid-root model)' if name=='natural_gasoline' else '')
        ax.set(title=title,xlabel='Volume recovery (%)',ylabel='dT/dx along path (C per mole fraction)')
        ax.set_yscale('symlog',linthresh=100)
        ax.grid(alpha=.2);ax.legend(fontsize=6,ncol=2)
    fig.suptitle('Sampled composition sensitivities | 200 steps, h = 0.5 percentage points\nSymmetric logarithmic vertical scale; points are not joined across possible singularities',fontsize=11)
    fig.savefig(out/'composition_sensitivity.png',dpi=220);plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,(name,data) in zip(axes.ravel(),allruns.items()):
        component=max(data['spec']['mole_percent'],key=data['spec']['mole_percent'].get)
        curve=data['200']['curve']
        x=[r['x_'+component] for r in curve];T=[r['T_C'] for r in curve]
        R=[r['R_percent'] for r in curve]
        ax.plot(x,T,lw=.8,color='gray')
        scatter=ax.scatter(x,T,c=R,s=9,cmap='viridis')
        ax.set(xlabel=f'Pot mole fraction: {component}',ylabel='Pot temperature (C)',
               title=data['spec']['label']+(' (formal model)' if name=='natural_gasoline' else ''))
        ax.grid(alpha=.2)
        fig.colorbar(scatter,ax=ax,label='Recovery (%)',shrink=.8)
    fig.suptitle('Temperature-composition trajectories | most abundant feed component',fontsize=11)
    fig.savefig(out/'temperature_composition.png',dpi=220);plt.close(fig)


# ---- Run orchestration and saved outputs ----
"""One-command reproduction of all four feeds, two grids, slopes and checks.

Usage: python Rayleigh_Project_Final.py
No external thermodynamic package, live property lookup, or report generator is
needed. Natural gasoline is deliberately retained at the specified conditions;
its early receiver fails the stable-liquid requirement. Outputs flag this.
"""
# Avoid expensive thread launch overhead for the small dense Newton systems.





BASE=Path(__file__).resolve().parent
OUT=BASE/'Rayleigh_Results'


def json_default(v):
    if isinstance(v,np.ndarray): return v.tolist()
    if isinstance(v,np.generic): return v.item()
    raise TypeError(type(v).__name__)


def write_json(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2,default=json_default),encoding='utf-8')


def write_csv(name,rows):
    if not rows: return
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def curve_rows(eos,sim,states):
    rows=[]
    for s in states:
        x=s.m/s.m.sum()
        v=0. if s.V==0 else eos.receiver(s.d)[0]
        row={'V_coordinate_cm3':s.V,'R_percent':.95*s.V,
             'T_C':s.bubble.T-273.15,'L_mol':s.m.sum(),
             'N_mol':s.d.sum(),'V_reconstructed_cm3':v,
             'volume_error_cm3':v-s.V,'bubble_log_residual':s.bubble.residual}
        for i,name in enumerate(eos.names):
            row['x_'+name]=x[i];row['y_'+name]=s.bubble.y[i]
            row['pot_mol_'+name]=s.m[i];row['receiver_mol_'+name]=s.d[i]
        rows.append(row)
    return rows


def receiver_checks(eos,sim,states,nsteps):
    """Check bubble-T margin at every accepted stage and every endpoint.

    Full multi-start TPD searches are also made at the feed, initial condensate,
    first receiver, minimum-margin receiver, midpoint and final receiver.
    A negative TPD supplies a direct counterexample to liquid stability.
    """
    checks=[]
    minTb=np.inf;minq=None
    # Include the limiting first condensate; the empty receiver has no q.
    candidates=[('initial_condensate_limit',0.,states[0].bubble.y)]
    candidates += [('endpoint',s.V,s.d/s.d.sum()) for s in states[1:]]
    for record in sim.newton_records:
        if record['tag']!='main': continue
        for c,d in zip(C,record['stage_receiver_mol']):
            d=np.array(d)
            candidates.append(('stage',record['V_in']+c*record['dv'],d/d.sum()))
    seed=None;oldq=None
    for kind,V,q in candidates:
        if seed is not None:
            seed=seed.copy();seed[1:]+=np.log(q/oldq)
        b=eos.bubble(q,seed)
        seed,oldq=b.variables,q
        margin=b.T-TR
        checks.append({'kind':kind,'V_coordinate_cm3':V,'R_percent':.95*V,
                       'receiver_bubble_C':b.T-273.15,
                       'bubble_margin_above_15C_K':margin,
                       'below_bubble_temperature':bool(margin>=-1e-8)})
        if b.T<minTb: minTb,minq=b.T,q
    representative=[('feed',sim.z),('initial_condensate_limit',states[0].bubble.y),
                    ('first_receiver',states[1].d/states[1].d.sum()),
                    ('minimum_bubble_margin',minq),
                    ('mid_receiver',states[len(states)//2].d/states[len(states)//2].d.sum()),
                    ('final_receiver',states[-1].d/states[-1].d.sum())]
    tpd={label:eos.stability(q,'full') for label,q in representative}
    failed=sum(not r['below_bubble_temperature'] for r in checks)
    return checks,{'points_checked':len(checks),'failed_bubble_margin_points':failed,
                   'minimum_receiver_bubble_C':float(minTb-273.15),
                   'TPD_representative_checks':tpd,
                   'stable_liquid_condition_satisfied':bool(failed==0 and all(
                       r['min_tpd']>=-1e-8 for r in tpd.values())),
                   'stability_note':'Multi-start TPD is numerical evidence, not a global proof; unconverged searches are reported.'}


def make_plots(allruns,slopes,phase_boundary):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'figure.dpi':130,'savefig.dpi':220})
    colors={'natural_gasoline':'#d27a1d','naphtha':'#2176b5',
            'lpg':'#8753a7','kerosene':'#287b5a'}
    fig,axes=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,(name,data) in zip(axes.ravel(),allruns.items()):
        spec=data['spec'];a=data['100']['curve'];b=data['200']['curve']
        ax.plot([r['R_percent'] for r in a],[r['T_C'] for r in a],
                color=colors[name],lw=2,label='100 steps')
        ax.plot([r['R_percent'] for r in b],[r['T_C'] for r in b],
                color='black',ls='--',lw=.9,label='200 steps')
        ax.set(title=f"{spec['label']} | {spec['P_bar']:g} bar absolute",
               xlabel='Volume recovery (%)',ylabel='Pot equilibrium temperature (°C)',xlim=(0,95))
        ax.text(.03,.94,spec['curve_type'],transform=ax.transAxes,va='top',fontsize=9)
        if name=='natural_gasoline':
            ax.axvspan(0,phase_boundary,color='#b63535',alpha=.14)
            ax.text(.03,.83,'Formal liquid-root model:\nearly receiver is not stable liquid at 15 °C',
                    transform=ax.transAxes,va='top',fontsize=8,color='#9c2525')
        ax.grid(alpha=.2);ax.legend(loc='lower right',fontsize=8)
    fig.savefig(OUT/'temperature_recovery.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for name in ['natural_gasoline','naphtha','kerosene']:
        data=allruns[name];b=data['200']['curve']
        label=data['spec']['label']+(' (formal liquid-root model)' if name=='natural_gasoline' else '')
        ax.plot([r['R_percent'] for r in b],[r['T_C'] for r in b],label=label,color=colors[name],lw=2)
    ax.set(xlabel='Volume recovery (%)',ylabel='Pot equilibrium temperature (°C)',
           title='Simulated D86-style curves | 1.01325 bar absolute',xlim=(0,95))
    ax.legend();ax.grid(alpha=.2);fig.savefig(OUT/'atmospheric_curves.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    d=allruns['lpg']['200']['curve']
    ax.plot([r['R_percent'] for r in d],[r['T_C'] for r in d],color=colors['lpg'],lw=2)
    ax.set(xlabel='Volume recovery (%)',ylabel='Pot equilibrium temperature (°C)',
           title='LPG | Pressurized analogue | 15.00 bar absolute',xlim=(0,95))
    ax.grid(alpha=.2);fig.savefig(OUT/'lpg_curve.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for name in allruns:
        rr=[r for r in slopes if r['feed']==name and r['nsteps']==200 and r['h_percentage_points']==.5]
        ax.plot([r['R_percent'] for r in rr],[r['slope_C_per_percentage_point'] for r in rr],
                'o-',label=allruns[name]['spec']['label'],color=colors[name])
    ax.set(xlabel='Volume recovery (%)',ylabel='dT/dR (°C per percentage point)',
           title='Seven-point, sixth-order slope estimates | h = 0.5 percentage points')
    ax.legend();ax.grid(alpha=.2);fig.savefig(OUT/'sampled_slopes.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for name,data in allruns.items():
        h=data['200']['newton_history_example']['history']
        ax.semilogy([r['iteration'] for r in h],[r['scaled_residual'] for r in h],
                    'o-',label=data['spec']['label'],color=colors[name])
    ax.set(xlabel='Outer Newton iteration',ylabel='Maximum scaled stage residual',
           title='Gauss stage Newton convergence | last 0.5 cm³ step')
    ax.legend();ax.grid(alpha=.2);fig.savefig(OUT/'newton_convergence.png');plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-reference',action='store_true',help='Skip optional independent DOP853 verification')
    parser.add_argument('--install-missing',action='store_true',help='Explicitly allow pip to install missing libraries; no exact versions are forced')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    cases=load_cases(BASE)
    allruns={};slopes=[];endpoints=[];refinement=[];comparison=[];stencil_rows=[]
    composition_rows=[]
    natural_sim=None;natural_states=None
    write_json('scheme_checks.json',check_schemes())
    start=time.perf_counter()
    for name,(eos,z,spec) in cases.items():
        print(f'\n{name}: {eos.n} active species; P={eos.P:g} bar absolute',flush=True)
        checks=check_properties(eos,z)
        allruns[name]={'spec':spec,'property_derivative_checks':checks}
        for nsteps in [100,200]:
            sim=GaussRayleigh(eos,z);states=sim.integrate(nsteps)
            runs={'F_mol':sim.F,'curve':curve_rows(eos,sim,states),
                  'endpoint_T_C':float(states[-1].bubble.T-273.15),
                  'endpoint_L_mol':float(states[-1].m.sum()),
                  'endpoint_x':(states[-1].m/states[-1].m.sum()).tolist(),
                  'endpoint_receiver_cm3':float(eos.receiver(states[-1].d)[0]),
                  'endpoint_volume_error_cm3':float(eos.receiver(states[-1].d)[0]-100.),
                  'newton_history_example':sim.newton_records[-1],
                  'rhs_derivative_check':check_rhs(sim,states[nsteps//2])}
            write_csv(f'{name}_{nsteps}_curve.csv',runs['curve'])
            # Check all prescribed endpoint and interior-stage receiver states.
            pc,pdiag=receiver_checks(eos,sim,states,nsteps)
            write_csv(f'{name}_{nsteps}_receiver_phase.csv',pc)
            runs['phase_validation']=pdiag
            sampled={}
            for R in [10.,30.,50.,70.,85.]:
                for h in [1.,.5]:
                    Ts=[]
                    for k in range(-3,4):
                        target=round(R+k*h,8)
                        if target not in sampled:
                            sampled[target]=sim.sample(states,target)
                        Ts.append(sampled[target].bubble.T-273.15)
                        stencil_rows.append({'feed':name,'nsteps':nsteps,
                            'R_center_percent':R,'h_percentage_points':h,'k':k,
                            'R_stencil_percent':target,'V_stencil_cm3':V0*target/100,
                            'T_stencil_C':sampled[target].bubble.T-273.15})
                    slopes.append({'feed':name,'nsteps':nsteps,'R_percent':R,
                                   'h_percentage_points':h,
                                   'slope_C_per_percentage_point':slope7(Ts,h)})
            additional=composition_sensitivity_for_grid(sim,sampled,name,nsteps)
            composition_rows.extend(additional)
            runs['composition_sensitivity']=additional
            for R,s in sorted(sampled.items()):
                for i,component in enumerate(eos.names):
                    comparison.append({'feed':name,'nsteps':nsteps,'R_percent':R,
                                       'T_C':s.bubble.T-273.15,'component':component,
                                       'x_pot':s.m[i]/s.m.sum(),'y_vapor':s.bubble.y[i]})
            runs['diagnostics']={'max_scaled_outer_residual':sim.max_outer_residual,
                                 'max_abs_volume_error_cm3':sim.max_volume_error,
                                 'max_euler_volume_error_cm3':sim.max_euler_error,
                                 'max_component_balance_error_mol':sim.max_balance_error,
                                 'min_stage_remaining_fraction':sim.min_stage_pot_fraction,
                                 'minimum_endpoint_pot_mole_fraction':float(min(
                                     np.min(s.m/s.m.sum()) for s in states)),
                                 'main_steps':nsteps,
                                 'sample_substeps':sum(r['tag']=='sample' for r in sim.newton_records),
                                 'automatic_main_subdivision_used':False}
            write_json(f'{name}_{nsteps}_newton.json',sim.newton_records)
            allruns[name][str(nsteps)]=runs
            if name=='natural_gasoline' and nsteps==200:
                natural_sim,natural_states=sim,states
            for component,x in zip(eos.names,runs['endpoint_x']):
                endpoints.append({'feed':name,'nsteps':nsteps,'P_bar_abs':eos.P,
                                  'T_final_C':runs['endpoint_T_C'],'F_mol':sim.F,
                                  'L_final_mol':runs['endpoint_L_mol'],
                                  'receiver_volume_cm3':runs['endpoint_receiver_cm3'],
                                  'component':component,'x_final':x,
                                  'receiver_liquid_condition_pass':pdiag['stable_liquid_condition_satisfied']})
            print('  phase validation:',pdiag['stable_liquid_condition_satisfied'],
                  '; minimum receiver bubble temperature =',pdiag['minimum_receiver_bubble_C'],'C',flush=True)
        a,b=allruns[name]['100'],allruns[name]['200']
        grid_slopes=lambda grid,h:[r['slope_C_per_percentage_point'] for r in slopes
            if r['feed']==name and r['nsteps']==grid and r['h_percentage_points']==h]
        refinement.append({'feed':name,'T200_minus_T100_C':b['endpoint_T_C']-a['endpoint_T_C'],
                           'max_abs_x200_minus_x100':float(np.max(abs(np.array(a['endpoint_x'])-b['endpoint_x']))),
                           'L200_minus_L100_mol':b['endpoint_L_mol']-a['endpoint_L_mol'],
                           'max_slope_grid_change_h1':float(np.max(abs(np.array(grid_slopes(200,1.))-grid_slopes(100,1.)))),
                           'max_slope_grid_change_h05':float(np.max(abs(np.array(grid_slopes(200,.5))-grid_slopes(100,.5))))})
        allruns[name]['refinement_per_component']=[
            {'component':comp,'x100':x1,'x200':x2,'change':x2-x1}
            for comp,x1,x2 in zip(eos.names,a['endpoint_x'],b['endpoint_x'])]
        if not args.skip_reference:
            print('  independent log-inventory/DOP853 verification...',flush=True)
            ref=independent_reference(eos,z)
            for grid in ['100','200']:
                ref[f'T{grid}_minus_reference_C']=allruns[name][grid]['endpoint_T_C']-ref['T_C']
                ref[f'max_abs_x{grid}_minus_reference']=float(np.max(abs(
                    np.array(allruns[name][grid]['endpoint_x'])-ref['x'])))
            allruns[name]['independent_reference']=ref
        allruns[name]['max_equilibrium_log_residual']=eos.max_equilibrium_residual
        allruns[name]['max_fugacity_difference_bar']=eos.max_fugacity_difference_bar
        allruns[name]['equilibrium_solve_calls']=eos.equilibrium_calls
        write_json('results.json',allruns)  # checkpoint at completed feed boundaries
    # Locate the formal-model receiver's bubble-T crossing without altering inputs.
    eos,z,spec=cases['natural_gasoline']
    def crossing(V):
        s=natural_sim.sample(natural_states,.95*V)
        return eos.bubble(s.d/s.d.sum()).T-TR
    boundary=brentq(crossing,1e-3,40.,xtol=2e-8)
    phase_boundary=.95*boundary
    allruns['natural_gasoline']['receiver_liquid_boundary']={
        'formal_model_V_cm3':boundary,'formal_model_R_percent':phase_boundary,
        'interpretation':'Receiver is unstable as a homogeneous liquid before this crossing at 15 C and 1.01325 bar. No feed, pressure, or volume-basis change was made.'}
    for name,(eos,z,spec) in cases.items():
        allruns[name]['max_equilibrium_log_residual']=eos.max_equilibrium_residual
        allruns[name]['max_fugacity_difference_bar']=eos.max_fugacity_difference_bar
        allruns[name]['equilibrium_solve_calls']=eos.equilibrium_calls
    write_csv('slopes.csv',slopes);write_csv('endpoints.csv',endpoints)
    write_csv('refinement.csv',refinement);write_csv('sampled_compositions.csv',comparison)
    write_csv('stencil_temperatures.csv',stencil_rows)
    write_json('results.json',allruns)
    make_plots(allruns,slopes,phase_boundary)
    write_csv('composition_sensitivity.csv',composition_rows)
    write_csv('composition_sensitivity_refinement.csv',sensitivity_refinement(composition_rows))
    make_sensitivity_plots(allruns,composition_rows,OUT)
    write_json('run_environment.json',{'python':platform.python_version(),
        'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__,
        'runtime_seconds':time.perf_counter()-start,
        'reference_skipped':args.skip_reference,
        'unchanged_original_conditions':True})
    print('\nCompleted all numerical checks and outputs.',flush=True)
    print('IMPORTANT: natural gasoline fails the early stable-liquid receiver condition.',flush=True)
    print(f'Formal-model crossing: {boundary:.8f} cm3, R={phase_boundary:.8f}%.',flush=True)
    for name,data in allruns.items():
        print(name,'T_final_200_C=',data['200']['endpoint_T_C'],flush=True)





# ---- Complete English explanations, saved with the results ----
ENGLISH_EXPLANATION = "# Rayleigh Batch Distillation: Mathematical Model, Numerical Method, and Results\n\nAdvanced Numerical Methods in Chemical Engineering, Fall 2026.\n\nThese notes explain the supplied Python implementation and its verified\nbaseline results. They include the mathematical derivations and engineering\ninterpretation needed for the later submission report. Numerical values below\nrefer to the supplied feeds and ChemSep property snapshot.\n\n## 1. Assumptions, pressure interpretation, and units\n\nThe pot is perfectly mixed. Vapor leaves in equilibrium with the instantaneous\npot liquid. There is no reflux, reaction, material loss, or significant vapor\nholdup. The withdrawn vapor is assumed completely condensed into the receiver.\nStill and receiver pressures are equal and constant for each feed. Volumes are\nevaluated at 15 C and the applicable case pressure. The temperature plotted on\nthe recovery curve is the pot bubble temperature, not the receiver temperature.\n\n| Feed | Absolute pressure / bar | Active species | Stage unknowns |\n|---|---:|---:|---:|\n| Natural gasoline | 1.01325 | 9 | 27 |\n| Naphtha | 1.01325 | 10 | 30 |\n| LPG | 15.00 | 4 | 12 |\n| Kerosene, Case D | 1.01325 | 10 | 30 |\n\nThe atmospheric-pressure instruction in the additional run conditions is\ninterpreted as applying to Case D; LPG retains the explicit 15 bar pressure\nspecified in the feed/operating-conditions section.\n\nUse kelvin, bar, mol, and cm3 consistently, with\n\n\\[\nR_g=83.1446261815324\\;\\mathrm{bar\\,cm^3\\,mol^{-1}\\,K^{-1}},\n\\qquad T_r=288.15\\;\\mathrm K.\n\\]\n\nThe initial measured charge and recovery definition are\n\n\\[\nV_0=100/0.95=105.2631578947\\;\\mathrm{cm^3},\\qquad\n\\mathcal R=100V/V_0.\n\\]\n\nThus 1 cm3 corresponds to 0.95 percentage points of recovery. The coarse\nendpoints are 0, 0.95, 1.90, ..., 95 percent. A 95 percent volume recovery is\nnot a 95 percent mole recovery.\n\n## 2. Peng-Robinson equation and mixing rules\n\nThe original, non-translated PR equation is used throughout:\n\n\\[\nP=\\frac{R_gT}{v-b}-\\frac{a}{v^2+2bv-b^2}.\n\\]\n\nFor each component,\n\n\\[\na_i(T)=0.45724\\frac{R_g^2T_{c,i}^2}{P_{c,i}}\\alpha_i(T),\\qquad\nb_i=0.07780\\frac{R_gT_{c,i}}{P_{c,i}},\n\\]\n\n\\[\n\\alpha_i(T)=\\left[1+\\kappa_i\\left(1-\\sqrt{T/T_{c,i}}\\right)\\right]^2,\n\\]\n\n\\[\n\\kappa_i=0.37464+1.54226\\omega_i-0.26992\\omega_i^2.\n\\]\n\nFor a normalized phase composition q,\n\n\\[\na_{ij}=\\sqrt{a_i a_j}(1-k_{ij}),\\quad k_{ij}=0,\\qquad\na=\\sum_i\\sum_jq_iq_ja_{ij},\\qquad b=\\sum_iq_ib_i.\n\\]\n\nDefine\n\n\\[\nA=\\frac{aP}{R_g^2T^2},\\qquad B=\\frac{bP}{R_gT},\\qquad Z=\\frac{Pv}{R_gT}.\n\\]\n\nThe compressibility polynomial is\n\n\\[\nC(Z,A,B)=Z^3-(1-B)Z^2+(A-2B-3B^2)Z-AB+B^2+B^3=0.\n\\]\n\nThe molar volume is v = Z Rg T / P. Admissible roots must satisfy Z > B and\nnegative isothermal dP/dv. In a three-real-root region, the smallest admissible\nroot represents the liquid branch and the largest represents the vapor branch.\nRoot selection alone does not establish global phase stability.\n\nThe component fugacity coefficient is\n\n\\[\n\\begin{aligned}\n\\ln\\phi_i={}&\\frac{b_i}{b}(Z-1)-\\ln(Z-B)\\\\\n&-\\frac{A}{2\\sqrt2B}\n\\left[\\frac{2\\sum_jq_ja_{ij}}a-\\frac{b_i}b\\right]\n\\ln\\frac{Z+(1+\\sqrt2)B}{Z+(1-\\sqrt2)B}.\n\\end{aligned}\n\\]\n\nThe same constants, mixing rules, and algebra are used in liquid properties,\nvapor properties, receiver volumes, and every derivative.\n\n## 3. Bubble-point equations and the inner Newton solve\n\nFor a specified pot-liquid composition x and pressure P, the unknowns are T and\nthe n equilibrium vapor fractions. Equality of component fugacities and vapor\nclosure give n+1 equations:\n\n\\[\nx_i\\phi_i^L=y_i\\phi_i^V,\\qquad \\sum_i y_i=1.\n\\]\n\nPositive variables are enforced by T = exp(tau) and eta_i = exp(u_i). During\nNewton trials, let S = sum(eta_i) and use the normalized composition\ntilde(y)_i = eta_i/S inside the vapor EOS. The residual extension is\n\n\\[\nr_i^{eq}=\\ln x_i+\\ln\\phi_i^L-u_i-\\ln\\phi_i^V(\\widetilde{\\boldsymbol y}),\n\\qquad r_{n+1}^{eq}=S-1.\n\\]\n\nAt convergence, S = 1 and eta = y, recovering the original equations exactly.\nThe normalized EOS composition is not substituted for eta in the fugacity\nresidual during unconverged trials.\n\nThe softmax Jacobian is diag(y) - y y^T. It is used with analytic PR\ntemperature/composition derivatives to assemble the inner Newton Jacobian.\nA Wilson correlation supplies an initial guess only; it does not replace the\nPR equilibrium calculation. Nearby converged states supply warm starts, with\nthe Wilson guess retained as a fallback.\n\nFor these four subcritical feeds, a nominal solution is rejected if it collapses\nto the same phase: a vapor/liquid molar-volume ratio below 1.5 or virtually\nidentical compositions triggers rejection. These safeguards are intended for\nthe assigned feeds, not for a general near-critical solver.\n\n## 4. Inventory balances and the volume coordinate\n\nLet F be the initial feed moles, z its composition, d_i the cumulative receiver\ninventory, N = sum(d_i), and L the remaining pot moles. The feed molar volume\nis evaluated at the measurement conditions:\n\n\\[\nF=\\frac{V_0}{v^L(T_r,P,\\boldsymbol z)}.\n\\]\n\nComponent and total balances give\n\n\\[\nL=F-N,\\qquad Lx_i+d_i=Fz_i,\\qquad\nx_i=\\frac{Fz_i-d_i}{F-\\sum_jd_j}.\n\\]\n\nFor N > 0, the cumulative receiver composition and extensive volume are\n\n\\[\nq_i=d_i/N,\\qquad V(\\boldsymbol d)=N v^L(T_r,P,\\boldsymbol q).\n\\]\n\nAt the empty receiver, V(0) = 0 is assigned directly; division by N is avoided.\nNonphysical trial inventories are rejected.\n\nThe differential Rayleigh balance is dd_i = y_i* dN. Define the receiver\npartial molar volumes at fixed Tr, P, and all other component amounts:\n\n\\[\n\\bar v_i=\\left(\\frac{\\partial V}{\\partial d_i}\\right)_{T_r,P,d_{j\\ne i}}.\n\\]\n\nThen\n\n\\[\ndV=\\sum_i\\bar v_i\\,dd_i\n=\\left(\\sum_i\\bar v_i y_i^*\\right)dN.\n\\]\n\nTherefore the required receiver-volume ODE is\n\n\\[\n\\boxed{g_i(\\boldsymbol d)=\\frac{dd_i}{dV}\n=\\frac{y_i^*}{\\sum_m\\bar v_m y_m^*}.}\n\\]\n\nPartial volumes have units cm3/mol and g has units mol/cm3. Partial volumes use\nthe cumulative receiver composition; the equilibrium vapor uses the current pot\ncomposition. These are generally different mixtures.\n\n## 5. Analytic partial molar volumes\n\nAt fixed receiver temperature and pressure, implicit differentiation of C = 0\ngives Z_A = -C_A/C_Z and Z_B = -C_B/C_Z, with\n\n\\[\nC_A=Z-B,\\qquad\nC_B=Z^2-(2+6B)Z-A+2B+3B^2,\n\\]\n\n\\[\nC_Z=3Z^2-2(1-B)Z+A-2B-3B^2.\n\\]\n\nWriting s_i = sum_j(q_j a_ij), differentiation of the normalized mixing rules\nwith respect to component moles gives\n\n\\[\nN\\frac{\\partial a}{\\partial d_i}=2(s_i-a),\\qquad\nN\\frac{\\partial b}{\\partial d_i}=b_i-b.\n\\]\n\nSince V = N Rg Tr Z/P,\n\n\\[\n\\boxed{\\bar v_i=\\frac{R_gT_r}{P}\n\\left[Z+2A Z_A\\left(\\frac{s_i}a-1\\right)\n+B Z_B\\left(\\frac{b_i}b-1\\right)\\right].}\n\\]\n\nEuler homogeneity requires sum_i(q_i partial(v)_i) = v. The implementation\nchecks this identity and compares the analytic result against central numerical\ndifferences of the extensive volume, using a sequence of perturbation sizes.\n\n## 6. Three-interior-stage Gauss collocation\n\nThe mapped Gauss nodes are\n\n\\[\n\\boldsymbol c=\\left(\\frac12-\\frac{\\sqrt{15}}{10},\\frac12,\n\\frac12+\\frac{\\sqrt{15}}{10}\\right).\n\\]\n\nWith Lagrange basis polynomials ell_k through these nodes,\n\n\\[\n\\ell_k(t)=\\prod_{m\\ne k}\\frac{t-c_m}{c_k-c_m},\\qquad\n\\mathsf A_{jk}=\\int_0^{c_j}\\ell_k(t)\\,dt.\n\\]\n\nExplicit integration gives\n\n\\[\n\\mathsf A=\\begin{bmatrix}\n5/36 & 2/9-\\sqrt{15}/15 & 5/36-\\sqrt{15}/30\\\\\n5/36+\\sqrt{15}/24 & 2/9 & 5/36-\\sqrt{15}/24\\\\\n5/36+\\sqrt{15}/30 & 2/9+\\sqrt{15}/15 & 5/36\n\\end{bmatrix},\n\\quad \\boldsymbol b=(5/18,4/9,5/18).\n\\]\n\nFor inlet inventory d0, all three receiver stages are solved simultaneously:\n\n\\[\nr_{i,j}=d_i^{(j)}-d_i^0-\\Delta V\\sum_{k=1}^3\\mathsf A_{jk}g_i(\\boldsymbol d^{(k)})=0.\n\\]\n\nThe endpoint is\n\n\\[\nd_i^{end}=d_i^0+\\Delta V\\sum_{k=1}^3b_k g_i(\\boldsymbol d^{(k)}).\n\\]\n\nThe block Jacobian is\n\n\\[\n\\frac{\\partial r_{i,j}}{\\partial d_\\ell^{(m)}}\n=\\delta_{jm}\\delta_{i\\ell}-\\Delta V\\mathsf A_{jm}\n\\frac{\\partial g_i(\\boldsymbol d^{(m)})}{\\partial d_\\ell^{(m)}}.\n\\]\n\nPot compositions, bubble equilibria, and receiver density factors are recomputed\nat every trial. No linear interpolation of pot compositions is used. The formal\nGauss order is six for sufficiently smooth problems; achieved accuracy is\nmeasured by refinement and an independent integration rather than assumed.\n\nAll stages lie inside a step. For the empty receiver, a physical initial guess is\n\n\\[\n\\boldsymbol d^{(j)}_{guess}=c_j\\Delta V\\,\n\\frac{\\boldsymbol y^0}{v^L(T_r,P,\\boldsymbol y^0)}.\n\\]\n\nNo partial molar volume at zero inventory is needed.\n\n### Inventory scaling and trace components\n\nTo avoid catastrophic cancellation when volatile species are almost exhausted,\nthe stage unknowns are represented as\n\n\\[\nH_{j,i}=\\frac{d_i^{(j)}-d_i^0}{m_i^0},\\qquad\nd_i^{(j)}=d_i^0+m_i^0H_{j,i},\\qquad\nm_i^{(j)}=m_i^0(1-H_{j,i}).\n\\]\n\nHere m_i is the remaining pot inventory. This is an invertible affine\nreparameterization of the required 3n receiver-stage unknowns. Pot and receiver\namounts are carried separately and updated with the same withdrawal. Tiny pot\namounts are not reconstructed by subtracting nearly equal cumulative numbers.\n\nAn exponential-depletion approximation initializes H. It is only a Newton\nguess; the accepted result solves the Gauss residuals. No automatic subdivision\nof the prescribed main grids was needed in the recorded runs.\n\n## 7. Analytic stage Jacobians and solver settings\n\nLet w contain the inner equilibrium variables. Implicit sensitivities satisfy\n\n\\[\nJ_{eq}\\frac{\\partial\\boldsymbol w}{\\partial\\boldsymbol x}\n=-\\frac{\\partial\\boldsymbol r_{eq}}{\\partial\\boldsymbol x}.\n\\]\n\nThe vapor sensitivity follows from the softmax Jacobian. Also,\n\n\\[\n\\frac{\\partial x_i}{\\partial d_j}=(x_i-\\delta_{ij})/L.\n\\]\n\nIf D = partial(v)^T y and H_V is the extensive receiver-volume Hessian,\n\n\\[\nG=\\frac{\\partial\\boldsymbol g}{\\partial\\boldsymbol d}\n=\\frac{Y_d}{D}-\\frac{\\boldsymbol y}{D^2}\n\\left(\\bar{\\boldsymbol v}^{\\mathsf T}Y_d+\n\\boldsymbol y^{\\mathsf T}H_V\\right).\n\\]\n\nThe receiver Hessian is analytic as well. Further implicit derivatives are\n\n\\[\nZ_{AA}=-\\frac{C_{ZZ}Z_A^2+2Z_A}{C_Z},\n\\]\n\n\\[\nZ_{AB}=-\\frac{C_{ZZ}Z_AZ_B+Z_B+C_{ZB}Z_A-1}{C_Z},\n\\]\n\n\\[\nZ_{BB}=-\\frac{C_{ZZ}Z_B^2+2C_{ZB}Z_B+C_{BB}}{C_Z},\n\\]\n\nwhere C_ZZ = 6Z - 2(1-B), C_ZB = 2Z - 2 - 6B, and C_BB = -6Z + 2 + 6B.\nFor M(a,b) = Rg Tr Z(A(a),B(b))/P, alpha_i = 2(s_i-a), beta_i = b_i-b,\n\n\\[\n\\frac{\\partial^2V}{\\partial d_i\\partial d_j}=\n\\frac1N\\left[M_{aa}\\alpha_i\\alpha_j\n+M_{ab}(\\alpha_i\\beta_j+\\beta_i\\alpha_j)\n+M_{bb}\\beta_i\\beta_j+2M_a(a_{ij}-s_i-s_j+a)\\right].\n\\]\n\nHessian symmetry, H_V d = 0, and numerical-difference comparisons are checked.\n\n| Solver setting | Value |\n|---|---:|\n| Inner Newton maximum iterations | 35 |\n| Inner log-fugacity/closure stopping threshold | 3e-12 |\n| Maximum trial change in log(T) | 0.12 |\n| Maximum trial change in each u_i | 3 |\n| Outer Newton maximum iterations | 25 |\n| Maximum scaled outer residual at stopping | 2e-11 |\n| Independent DOP853 relative tolerance on log inventories | 2e-12 |\n| Independent DOP853 absolute tolerance on log inventories | 2e-13 |\n\nBoth Newton solvers use residual-decreasing line searches. Outer damping is\nlimited to keep 0 <= H < 1. Invalid inventories, inadmissible roots, and\nnonphysical endpoints are rejected rather than silently clipped. Actual final\nfugacity residuals are measured again using normalized y; they can be slightly\nabove the inner stopping threshold because of finite closure/roundoff errors.\n\n## 8. Derivation of the centered seven-point derivative\n\nLet Dcal = d/dRcal and let the shift E satisfy E T(Rcal) = T(Rcal+h).\nThen E = exp(h Dcal), so h Dcal = ln(E). Define\n\n\\[\n\\mathcal A=\\frac{E-E^{-1}}2=\\sinh(h\\mathcal D).\n\\]\n\nThe inverse series is\n\n\\[\nh\\mathcal D=\\operatorname{asinh}(\\mathcal A)\n=\\mathcal A-\\frac{\\mathcal A^3}{6}\n+\\frac{3\\mathcal A^5}{40}-\\frac{5\\mathcal A^7}{112}+\\cdots.\n\\]\n\nTruncating directly after Acal^5 would introduce shifts through E^(+/-5),\nrather than the required seven-point stencil. Introduce instead\n\n\\[\n\\mathcal B=E+E^{-1}-2,\\qquad\n\\mathcal A^2=\\mathcal B+\\mathcal B^2/4.\n\\]\n\nSubstituting and collecting powers gives\n\n\\[\nh\\mathcal D=\\mathcal A\\left(1-\\frac{\\mathcal B}{6}\n+\\frac{\\mathcal B^2}{30}-\\frac{\\mathcal B^3}{140}+\\cdots\\right).\n\\]\n\nSince Bcal is O(h^2), the sixth-order approximation is\n\n\\[\n\\mathcal D_6=\\frac{\\mathcal A}{h}\n\\left(1-\\frac{\\mathcal B}{6}+\\frac{\\mathcal B^2}{30}\\right).\n\\]\n\nExpanding in powers of E yields\n\n\\[\n\\boxed{\\mathcal D_6T(\\mathcal R)=\\frac{\n-T(\\mathcal R-3h)+9T(\\mathcal R-2h)-45T(\\mathcal R-h)\n+45T(\\mathcal R+h)-9T(\\mathcal R+2h)+T(\\mathcal R+3h)}{60h}.}\n\\]\n\nThe central coefficient is zero. The stencil still spans the seven positions\n-3h, -2h, -h, 0, h, 2h, 3h. Its leading truncation error is\n\n\\[\n\\mathcal D_6T-T'=\\frac{h^6}{140}T^{(7)}+O(h^8).\n\\]\n\nThe code checks polynomial moments through degree seven, including the\npositive coefficient 1/140.\n\n### Off-grid stencil temperatures\n\nFor each center Rcal = 10, 30, 50, 70, or 85 percent and h = 1.0 or 0.5\npercentage points, the needed receiver coordinate is\n\n\\[\nV_k=V_0(\\mathcal R+kh)/100.\n\\]\n\nFrom the preceding main-grid endpoint, a shortened Gauss step reaches this\nexact coordinate. Pot equilibrium is solved again there. Neither pot\ncomposition nor temperature is linearly interpolated. The main 100/200-step\ngrids remain unchanged. Slope units are degrees C per percentage point.\n\n## 9. Independent integration and validation results\n\nAn independent calculation uses t = ln(F/L) and logarithmic pot amounts:\n\n\\[\n\\frac{d\\ln m_i}{dt}=-\\frac{y_i}{x_i}.\n\\]\n\nIt uses DOP853 and stops at the event V(receiver) = 100 cm3. This changes both\nthe integration method and the independent coordinate. PR properties remain\nshared, so this comparison does not independently validate the EOS itself.\n\n### Final results on the 200-step grid\n\n| Feed | Final pot temperature / C | Final pot amount / mol |\n|---|---:|---:|\n| Natural gasoline, formal liquid-root model | 107.564237396845 | 0.0355153978175 |\n| Naphtha | 154.246335510534 | 0.0272221282435 |\n| LPG | 91.902295531529 | 0.0554523297387 |\n| Kerosene | 259.529164353832 | 0.0163952193124 |\n\nEvery active endpoint mole fraction is in `endpoints.csv` and `results.json`.\n\n### Refinement and equilibrium checks\n\n| Feed | T200 - T100 / C | Max absolute endpoint mole-fraction change | Maximum log-fugacity residual | Maximum fugacity difference / bar |\n|---|---:|---:|---:|---:|\n| Natural gasoline | -5.09763e-8 | 1.34935e-9 | 2.98939e-12 | 9.82461e-13 |\n| Naphtha | 5.26830e-8 | 9.99702e-10 | 3.08843e-12 | 9.12546e-13 |\n| LPG | -1.48547e-8 | 1.73218e-10 | 2.99821e-12 | 2.11348e-11 |\n| Kerosene | -3.59807e-9 | 4.49173e-10 | 3.13476e-12 | 6.80135e-13 |\n\nThe maximum final-temperature difference from the independent DOP853 solution\nis approximately 8.44e-10 C for the 200-step runs. The numerical agreement is\nstrong evidence for integration accuracy under the specified model, not proof\nthat every possible implementation error is absent.\n\nThe maximum component molar-balance discrepancy over the 200-step runs is\napproximately 3.33e-16 mol. A separate total mass-balance check at the recorded\nmain-grid endpoints weights each component residual by its molecular weight:\n\n\\[\ne_{mass}=\\sum_i M_i\\left(m_i+d_i-Fz_i\\right).\n\\]\n\nHere molecular weights M_i are in g/mol, so this error is in grams. Computing\nit from the saved inventory columns gives the following values. Molar residuals\nare not presented as mass-unit errors.\n\n| Feed | Maximum absolute total mass-balance error at 200-step main endpoints / g | Endpoint V(d_end) - 100 / cm3 |\n|---|---:|---:|\n| Natural gasoline | 3.17462e-14 | 5.68434e-14 |\n| Naphtha | 1.04031e-14 | 1.42109e-14 |\n| LPG | 2.38654e-14 | 5.68434e-14 |\n| Kerosene | 1.57048e-14 | 1.42109e-14 |\n\nAt the endpoint, the error V(d_end)-100 cm3 is at the floating-point roundoff\nscale. Across all endpoints and off-grid samples, the largest absolute volume\ncoordinate discrepancy on the 200-step runs is below 9e-14 cm3. This small\nvolume defect alone does not establish small temperature/composition error;\nthe grid and reference comparisons provide that additional evidence.\n\n### Example outer Newton history\n\nFor natural gasoline, the last 0.5 cm3 step starts at V = 99.5 cm3:\n\n| Iteration | Maximum scaled stage residual | Damping |\n|---:|---:|---:|\n| 0 | 2.448932345e-2 | 1.0 |\n| 1 | 2.219861181e-5 | 1.0 |\n| 2 | 1.951772077e-13 | converged |\n\nAll step histories are retained in the per-feed Newton JSON files. The inlet\nand outlet material balances are partly enforced algebraically, so their tiny\nresiduals are consistency checks rather than an independent error bound.\n\n## 10. Receiver stability and the natural-gasoline inconsistency\n\nFor a reference liquid composition q at the measurement conditions, the\ndimensionless tangent-plane distance for a trial composition w is\n\n\\[\n\\mathrm{TPD}(\\boldsymbol w)=\\sum_iw_i\\left[\n\\ln(w_i\\phi_i(T_r,P,\\boldsymbol w))\n-\\ln(q_i\\phi_i^L(T_r,P,\\boldsymbol q))\\right].\n\\]\n\nA significantly negative TPD gives a direct counterexample to homogeneous\nliquid stability. The code performs multi-start searches on both PR branches\nfor the feed and representative receiver compositions. Unconverged searches\nare reported. A finite search without a negative result is numerical evidence,\nnot a proof of a global minimum.\n\nReceiver bubble temperatures are also checked at all accepted stages and\nendpoints, including the limiting first condensate: 401 states on the 100-step\ngrid and 801 on the 200-step grid, per feed.\n\n| Natural-gasoline receiver state | Bubble temperature / C | Minimum TPD found at 15 C |\n|---|---:|---:|\n| Limiting first condensate | 12.781519 | -0.072619 |\n| First cumulative 1 cm3 | 12.969589 | -0.066468 |\n\nAt 15 C these mixtures are not stable homogeneous liquids. Along the formal\nliquid-root continuation, the receiver bubble temperature reaches 15 C at\nV approximately 11.213207 cm3, or recovery approximately 10.652546 percent.\n\nThe original feed, pressure, and volume basis are retained, as instructed.\nConsequently the **entire natural-gasoline result is conditional on the\nliquid-root receiver model**. The later bubble-temperature crossing does not\nretroactively make the preceding liquid-only volume path physically valid.\n\nFor the other feeds, the minimum receiver bubble temperatures found were\n50.325765 C for naphtha, 54.404353 C for LPG, and 190.087341 C for kerosene.\nRepresentative TPD searches did not find significant negative values for those\nliquids. This stability assessment addresses fluid phases within the specified\nEOS model; no separate solid-phase model is introduced.\n\n## 11. Slopes and local composition interpretation\n\nThe sampled slopes from the 200-step grid with h = 0.5 percentage points are:\n\n| Recovery / percent | Natural gasoline, formal model | Naphtha | LPG | Kerosene |\n|---:|---:|---:|---:|---:|\n| 10 | 0.436932 | 0.611004 | 0.099728 | 0.281943 |\n| 30 | 0.506241 | 0.607438 | 0.137759 | 0.337680 |\n| 50 | 0.675812 | 0.554951 | 0.207492 | 0.422658 |\n| 70 | 1.036864 | 0.728742 | 0.364249 | 0.590217 |\n| 85 | 1.056054 | 1.245040 | 0.690455 | 0.939315 |\n\nAll values are C per percentage point. Both h intervals and both integration\ngrids are included in `slopes.csv`. On these five sampling centers, the largest\nslope occurs at 85 percent for every feed. This does not establish the maximum\nover the full continuous recovery curve.\n\nThe composition dynamics give a more precise explanation than simply saying\nthat the remaining liquid becomes heavier. With D = sum_i(partial(v)_i y_i),\n\n\\[\n\\frac{dx_i}{dV}=\\frac{x_i-y_i}{LD},\\qquad\n\\frac{dT}{d\\mathcal R}=\\frac{V_0}{100LD}\n\\boldsymbol\\nabla_xT\\cdot(\\boldsymbol x-\\boldsymbol y).\n\\]\n\nThus the slope depends jointly on liquid-vapor composition differences, bubble\ntemperature sensitivity, receiver volume factors, and the shrinking pot amount.\nNo discontinuous composition jump is required.\n\n### Natural gasoline\n\nAt 85 percent, n-heptane and n-octane constitute approximately 36.62 and\n26.33 mol percent of the pot, while the two pentanes together are only\n0.755 mol percent. Butanes are essentially depleted. Vapor remains enriched in\nn-hexane: approximately 30.53 percent in vapor versus 14.81 percent in the pot.\nContinued preferential removal of the remaining lighter material shifts the\nsmall pot inventory toward the heavier retained species. The 85-percent slope\nis only slightly above the 70-percent value; the sampled data indicate a broad\nsteep region rather than an abrupt jump. The receiver-model caveat applies.\n\n### Naphtha\n\nAt 85 percent, n-nonane and n-decane together account for approximately\n56.42 percent of pot liquid but only 30.62 percent of vapor. The pentanes are\nnearly exhausted, while vapor is still relatively enriched in octane, toluene,\nand heptane. Removing those relatively volatile species from the diminished pot\ndrives the bubble temperature upward more rapidly than at the middle sampling\npoints.\n\n### LPG\n\nAt 85 percent, propane is approximately 21.36 percent of the pot but\n35.69 percent of vapor. Isopentane has risen from 2 percent in the feed to\n6.85 percent of the pot. The two butanes make up approximately 71.79 percent\nof the pot. Preferential propane withdrawal and retention of the less volatile\ncomponents increase the bubble temperature, with increasing composition\nsensitivity as the pot inventory falls. All comparisons refer to the 15 bar run.\n\n### Kerosene\n\nAt 85 percent, C14-C16 normal alkanes constitute approximately 64.04 percent\nof the pot but only 43.35 percent of vapor. Dodecane and tridecane together\nmake up about 28.80 percent of the pot and 42.54 percent of vapor. Continued\npreferential removal of this relatively lighter portion leaves more C14-C16\nmaterial and raises the bubble temperature. The wide boiling range and\ndecreasing pot inventory contribute to the larger late-recovery slope.\n\n## 12. Pressure effects and the naphtha-kerosene comparison\n\n### LPG pressure cannot be ignored\n\nThe LPG curve is evaluated at 15 bar, while the other curves are evaluated at\n1.01325 bar. Their temperature differences therefore cannot be attributed to\nfeed composition alone. Raising pressure increases the bubble temperature and\nhelps keep the C3-C4 mixture liquid at 15 C.\n\nTo isolate the pressure effect in this model, the following additional bubble\ncalculations hold the LPG liquid composition fixed. They are equilibrium\ncomparisons, not additional atmospheric distillation simulations:\n\n| Fixed LPG liquid composition | Pressure / bar | Bubble temperature / C | Propane/n-butane relative volatility |\n|---|---:|---:|---:|\n| Initial feed | 1.01325 | -31.442050 | 5.594539 |\n| Initial feed | 15.00 | 62.362167 | 2.308821 |\n| Pot composition from the 15 bar run at 85 percent | 1.01325 | -17.507760 | 4.880549 |\n| Same pot composition | 15.00 | 81.943500 | 2.122781 |\n\nRelative volatility is defined here as alpha(propane,n-butane) =\n(y_propane/x_propane)/(y_n-butane/x_n-butane). For these specific compositions,\nthe model predicts lower relative volatility at 15 bar. This is a calculated\nfinding for the stated mixture, not an assumed universal trend for every pair.\n\n### Naphtha versus kerosene at a common pressure\n\n| Recovery / percent | Naphtha temperature / C | Kerosene temperature / C | Kerosene minus naphtha / C |\n|---:|---:|---:|---:|\n| 10 | 86.902759 | 211.943634 | 125.040876 |\n| 85 | 137.109646 | 246.486955 | 109.377309 |\n\nBecause both runs use 1.01325 bar, this comparison isolates feed-composition\neffects within the same property model. Naphtha contains C5-C10 species,\nincluding cyclohexane, toluene, and ethylbenzene. Kerosene contains C9-C16 normal\nalkanes plus trans-decalin and 1-methylnaphthalene, which have substantially\nhigher characteristic boiling temperatures.\n\nAt 10 percent, naphtha still supplies appreciable pentanes and hexane to the\nvapor, whereas the kerosene vapor draws from a much heavier liquid inventory.\nAt 85 percent, naphtha is dominated by C8-C10 liquid species and kerosene by\nC13-C16 material. Kerosene therefore remains much hotter. The gap narrows from\napproximately 125.04 to 109.38 C because naphtha's pot temperature rises more\nover this recovery interval, as its lighter portion is removed.\n\n## 13. Data provenance and how to read numerical precision\n\nAll 21 critical-property/acentric-factor records are extracted from the same\nChemSep v8.3 snapshot distributed by DWSIM. Trans-decalin uses CAS 493-02-7;\n1-methylnaphthalene uses CAS 90-12-0. Neither is replaced with another isomer.\nSources, unit conversions, and the original snapshot SHA-256 are documented in\n`DATA_PROVENANCE.md` and the delivered input table.\n\nPR coefficients and mixing rules follow:\n\n- Peng and Robinson (1976), *A New Two-Constant Equation of State*,\n  https://doi.org/10.1021/i160057a011\n- NIST, original non-translated PR:\n  https://trc.nist.gov/TDE/Help/TDE103a/Model_Fitting_Control_Center/Activity_Coefficient_Model_Fitting/BinaryEOS-Peng-Robinson.htm\n- IDAES cubic-EOS fugacity documentation:\n  https://idaes-pse.readthedocs.io/en/stable/explanations/components/property_package/general/eos/cubic.html\n\nMore CSV digits are stored than should be reported as physically meaningful.\nTrace-component relative accuracy can be much poorer than the absolute\ncomposition error suggests. Numerical convergence does not remove uncertainty\nin properties, EOS modeling error, or the natural-gasoline receiver inconsistency.\nAtmospheric curves are labeled **simulated D86-style curves** and LPG a\n**pressurized analogue**, not ASTM D86 tests.\n\n\n## 14. Additional composition sensitivity, preserving the recovery analysis\n\nAll earlier sections and outputs are retained. This supplement addresses the\noral request for the trajectory derivative of pot temperature with respect to\neach active liquid-pot mole fraction, in addition to the written assignment's\nrecovery derivative. No feed, pressure, volume basis, or numerical grid is changed.\n\nAt fixed case pressure, along the evolving batch-distillation path,\n\n\\[\n\\left.\\frac{dT}{dx_i}\\right|_{path}\n=\\frac{dT/d\\mathcal R}{dx_i/d\\mathcal R}.\n\\]\n\nThe numerator and denominator both use the same previously derived centered\nseven-point, sixth-order operator D6 and the same seven uniformly spaced\nrecovery locations. Thus S_i = (D6 T)/(D6 x_i). The mole fractions themselves\nneed not be equally spaced. No linear interpolation is used. Sixth-order formal\ntruncation behavior requires sufficient smoothness and a nonzero denominator.\n\nThis is not an unconstrained partial derivative at fixed other mole fractions:\nall other components evolve along the path and their fractions sum to one.\nA negative value means temperature rises as that component's pot fraction falls\nalong the trajectory; it does not describe an independent component-addition\nexperiment. Units are C per unit mole fraction. Divide by 100 to express the\nsensitivity per one mol-percent.\n\nThe independent local model check uses the analytic inner Newton sensitivity\nsystem and the inventory balance:\n\n\\[\nJ_{eq}w_x=-r_{eq,x},\\quad\n\\frac{d\\boldsymbol x}{d\\mathcal R}=\n\\frac{V_0}{100LD}(\\boldsymbol x-\\boldsymbol y),\\quad\nD=\\bar{\\boldsymbol v}^{T}\\boldsymbol y,\n\\]\n\n\\[\n\\frac{dT}{d\\mathcal R}=\\boldsymbol\\nabla_x T\\cdot\n\\frac{d\\boldsymbol x}{d\\mathcal R}.\n\\]\n\nThe analytic ratio is compared to the finite-difference ratio. The EOS and\nstate solution are shared, so this is a derivative consistency check rather\nthan independent validation of the property model.\n\nNear a stationary composition, division by dx_i/dR is ill-conditioned. If either\nthe numerical or implicit composition rate is below the maximum of 1e-12 and\n256 machine-epsilon times the absolute weighted stencil sum, the program records\nan unresolved result rather than an arbitrary large finite value. This is a\nconservative numerical-resolution flag, not a rigorous error bound. A genuinely\nstationary composition can also make the path locally non-invertible.\n\nEvery active component is included at recovery centers 10, 30, 50, 70 and 85\npercent; both h=1 and h=0.5 percentage points and both 100/200-step grids are\nused. This adds 660 composition-sensitivity records and 330 fixed-h grid\ncomparisons while preserving all 80 previous recovery-slope entries.\n\nAdditional output files:\n\n- `composition_sensitivity.csv`: pot and vapor fractions, temperature, both\n  derivative factors, numerical and implicit composition sensitivities, units,\n  conditioning indicators, and the physical-case qualification.\n- `composition_sensitivity_refinement.csv`: component-by-component grid changes\n  at fixed differentiation interval.\n- `composition_sensitivity.png`: all component sensitivities, with a symmetric\n  logarithmic vertical scale and the chosen differentiation interval labeled.\n- `temperature_composition.png`: temperature versus the initially most abundant\n  component's pot fraction for each feed, colored by volume recovery.\n\nNatural gasoline remains a formal liquid-root continuation; its receiver\ninstability is retained in every supplemental sensitivity record. The later\nreceiver bubble-temperature crossing does not validate the earlier path.\n"
PROPERTY_PROVENANCE = "# Pure-component data provenance\n\nAll 21 records used by the numerical model are in `data/properties.csv`.\nNo live download is performed by the delivered program.\n\nPrimary data compilation: Harry Kooijman and Ross Taylor, **ChemSep v8.3 pure\ncomponent data (2021)**, as distributed with DWSIM in `chemsep1.xml`.\n\nRetrieved on 2026-12-05 from the DWSIM project's published data file:\n\nhttps://raw.githubusercontent.com/DanWBR/dwsim/master/DWSIM.Thermodynamics/Assets/Databases/chemsep1.xml\n\nSHA-256 of the complete XML snapshot used for extraction:\n\n`31e72c40b2b3b084161314c3262e227fcdd773c0bf2070bacbae9c5da203533f`\n\nThe delivered CSV is an explicitly identified extract and unit conversion, not\nan unmodified copy of the complete databank. Tc and omega are retained as in\nthe source; Pc is converted from Pa to bar by dividing by 100000. Source names\nand CAS numbers are retained alongside the assignment names. Normal boiling\npoints and molecular weights are included for identification and initialization\ncontext; the thermodynamic model itself uses Tc, Pc and omega.\n\nThe source XML identifies the Artistic License 2.0:\nhttps://www.perlfoundation.org/artistic-license-20.html\n\nChemSep project: http://www.chemsep.org/\n\n## Isomer identity checks\n\n| Assignment name | Source name | CAS | Tc / K | Pc / bar | omega |\n|---|---|---|---:|---:|---:|\n| trans-Decalin | Trans-decahydronaphthalene | 493-02-7 | 687.05 | 28.371 | 0.253611 |\n| 1-Methylnaphthalene | 1-methylnaphthalene | 90-12-0 | 772.0 | 36.0 | 0.348 |\n\nIsomer identities and a cross-check of selected critical constants:\n\nhttps://webbook.nist.gov/cgi/cbook.cgi?ID=C493027&Mask=4\n\nhttps://webbook.nist.gov/cgi/cbook.cgi?ID=C90120&Mask=4\n\nNIST is used for identity/constant cross-checks here; the CSV's acentric factors\nare ChemSep values, not values attributed to the NIST WebBook. No generic\ndecalin, cis-decalin or 2-methylnaphthalene record was substituted.\n\n## EOS references\n\nPeng, D.-Y.; Robinson, D. B. (1976). A New Two-Constant Equation of State.\nIndustrial & Engineering Chemistry Fundamentals 15(1), 59-64.\nhttps://doi.org/10.1021/i160057a011\n\nNIST documentation of original, non-translated PR and its mixing rules:\nhttps://trc.nist.gov/TDE/Help/TDE103a/Model_Fitting_Control_Center/Activity_Coefficient_Model_Fitting/BinaryEOS-Peng-Robinson.htm\n\nIDAES documentation of cubic EOS fugacity coefficients and mixing rules:\nhttps://idaes-pse.readthedocs.io/en/stable/explanations/components/property_package/general/eos/cubic.html\n\nThe implementation uses the standard alpha function with **sqrt(T/Tc)**,\nthe coefficients **0.45724**, **0.07780**, and kappa coefficients\n**0.37464, 1.54226, -0.26992**, consistently throughout all property and\nderivative calculations. Binary interaction parameters are zero, as assigned.\n"


def _run_standalone():
    OUT.mkdir(parents=True, exist_ok=True)
    input_dir = OUT / 'input_data'
    input_dir.mkdir(exist_ok=True)
    records = list(EMBEDDED_PROPERTIES.values())
    with (input_dir/'properties.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    (input_dir/'feeds.json').write_text(json.dumps(EMBEDDED_FEEDS, indent=2), encoding='utf-8')
    (OUT/'Project_Explanation_EN.md').write_text(ENGLISH_EXPLANATION, encoding='utf-8')
    (OUT/'DATA_PROVENANCE.md').write_text(PROPERTY_PROVENANCE, encoding='utf-8')
    main()
    print("\nOutput folder:", OUT.resolve(), flush=True)
    print("Open temperature_recovery.png for the curves.", flush=True)
    print("Open Project_Explanation_EN.md for the full mathematical explanation.", flush=True)


if __name__ == '__main__':
    _run_standalone()
