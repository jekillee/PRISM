"""
EFIT equilibrium data loader
Supports both 1D profile mapping and 2D poloidal cross-section data
"""

import numpy as np


def midplane_psi_n(r_grid, z_grid, psirz, simag, sibry, z0=0.0):
    """psi_N(t, R) on the R grid at Z = z0 for all time slices at once.

    Linear interpolation in Z between the two bracketing grid rows (exact when
    z0 is a grid row), i.e. the same result as scipy ``interp2d(kind='linear')``
    evaluated at the R grid points. ``psirz`` has shape (n_time, n_z, n_r).
    """
    z = np.asarray(z_grid, dtype=float)
    if z[0] > z[-1]:
        z = z[::-1]
        psirz = psirz[:, ::-1, :]
    j = int(np.clip(np.searchsorted(z, z0) - 1, 0, len(z) - 2))
    w = (z0 - z[j]) / (z[j + 1] - z[j])
    # Only the two bracketing rows are cast to float64 (avoids copying the full cube)
    psi_z0 = ((1.0 - w) * np.asarray(psirz[:, j, :], dtype=float)
              + w * np.asarray(psirz[:, j + 1, :], dtype=float))
    simag = np.asarray(simag, dtype=float)[:, None]
    sibry = np.asarray(sibry, dtype=float)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        return (psi_z0 - simag) / (sibry - simag)


def rho_tor_from_qpsi(qpsi):
    """Normalized toroidal rho on a uniform psi_N grid (0..1, len = qpsi.shape[1])
    for every time slice: rho_tor = sqrt(Phi/Phi_b), Phi = cumulative ∫ q dpsi_N.

    The boundary q (log-divergent at a separatrix) is replaced by a linear
    extrapolation of the two preceding points. Checked against a direct 2D
    toroidal-flux integral (∫F/R dA): agrees within ~1e-3, closer than \\RHOVN.
    """
    q = np.array(qpsi, dtype=float)
    q[:, -1] = 2.0 * q[:, -2] - q[:, -3]
    dx = 1.0 / (q.shape[1] - 1)
    phi = np.zeros_like(q)
    phi[:, 1:] = np.cumsum(0.5 * (q[:, 1:] + q[:, :-1]) * dx, axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.sqrt(phi / phi[:, -1:])


def interp_uniform_rows(x_new, y):
    """Row-wise linear interpolation (with linear extrapolation at both ends) of
    ``y`` (n_time, n) sampled on a uniform grid 0..1 at points ``x_new`` (n_time, m)."""
    n = y.shape[1]
    s = np.asarray(x_new, dtype=float) * (n - 1)
    idx = np.clip(np.floor(np.nan_to_num(s, nan=0.0, posinf=n, neginf=0.0)), 0, n - 2).astype(int)
    frac = s - idx
    lo = np.take_along_axis(y, idx, axis=1)
    hi = np.take_along_axis(y, idx + 1, axis=1)
    return lo + frac * (hi - lo)


class EFITLoader:
    """Loader for EFIT equilibrium data"""

    def __init__(self, config):
        self.config = config
        self.mds_ip = config.MDS_IP

    def get_time_info(self, shot_number, efit_tree):
        """Return ``(n, t_min, t_max)`` for (shot, tree): the number of EFIT time
        slices and the first/last slice time in **seconds**. Returns ``None`` if
        unavailable.

        Lightweight query: opens the tree, reads only ``\\gtime``, closes.
        """
        from MDSplus import Connection
        try:
            mds = Connection(self.mds_ip)
            mds.openTree(efit_tree, shot_number)
            time_arr = mds.get('\\gtime').data()
            mds.closeTree(efit_tree, shot_number)
            # efitrt1, efitrt2 store seconds; the others store milliseconds
            if efit_tree not in ['efitrt1', 'efitrt2']:
                time_arr = time_arr / 1e3
            n = len(time_arr)
            if n == 0:
                return None
            return (int(n), float(time_arr[0]), float(time_arr[-1]))
        except Exception:
            return None

    def get_limiter(self, shot_number, efit_tree):
        """Return ``(R_list, Z_list)`` of the EFIT limiter polygon for (shot, tree),
        or ``None`` if unavailable. Lightweight: reads only ``\\lim``."""
        import numpy as np
        from MDSplus import Connection
        try:
            mds = Connection(self.mds_ip)
            mds.openTree(efit_tree, shot_number)
            lim = np.asarray(mds.get('\\lim').data())
            mds.closeTree(efit_tree, shot_number)
            if lim.ndim != 2 or lim.shape[0] == 0:
                return None
            return (lim[:, 0].tolist(), lim[:, 1].tolist())
        except Exception:
            return None

    def load_efit_data(self, shot_number, efit_tree=None):
        """Load EFIT equilibrium data for 1D profile mapping (R -> psi_n, rho).

        All time slices are mapped at once (vectorized); psi_n/rho_pol/rho_tor
        are (n_time, n_R) arrays, so ``efit_data.psi_n[time_idx]`` is one profile.
        """
        from MDSplus import Connection
        from core.data_structures import EFITData

        if efit_tree is None:
            efit_tree = self.config.DEFAULT_EFIT_TREE

        try:
            mds = Connection(self.mds_ip)
            mds.openTree(efit_tree, shot_number)
            
            time_arr = mds.get('\\gtime').data()
            # efitrt1, efitrt2 use seconds; others use milliseconds
            if efit_tree not in ['efitrt1', 'efitrt2']:
                time_arr = time_arr / 1e3
            
            r_grid = mds.get('\\r').data()
            z_grid = mds.get('\\z').data()
            
            simag = mds.get('\\ssimag').data()
            sibry = mds.get('\\ssibry').data()
            psi_rz = mds.get('\\psirz').data()
            qpsi = mds.get('\\qpsi').data()
            
            mds.closeTree(efit_tree, shot_number)

            psi_n, rho_pol, rho_tor = self._map_midplane(
                r_grid, z_grid, psi_rz, simag, sibry, qpsi)
            return EFITData(time_arr, r_grid, psi_n, rho_pol, rho_tor)
            
        except Exception as e:
            raise RuntimeError(f"Failed to load EFIT data for shot {shot_number} from {efit_tree}: {str(e)}")
    
    def load_efit_2d(self, shot_number, efit_tree=None):
        """Load 2D EFIT data for poloidal cross-section visualization"""
        from MDSplus import Connection, MdsException
        from core.data_structures import EFITData2D

        if efit_tree is None:
            efit_tree = self.config.DEFAULT_EFIT_TREE

        try:
            mds = Connection(self.mds_ip)
            mds.openTree(efit_tree, shot_number)
            
            time_arr = mds.get('\\gtime').data()
            if efit_tree not in ['efitrt1', 'efitrt2']:
                time_arr = time_arr / 1e3
            
            r_grid = mds.get('\\r').data()
            z_grid = mds.get('\\z').data()
            simag = mds.get('\\ssimag').data()
            sibry = mds.get('\\ssibry').data()
            psirz = mds.get('\\psirz').data()
            
            # Boundary data - bdry_data shape: [nt, npts, 2]
            bdry_data = mds.get('\\bdry').data()
            bdry_r = bdry_data[:, :, 0]
            bdry_z = bdry_data[:, :, 1]
            nbdry = mds.get('\\nbdry').data()
            
            # Magnetic axis
            rmaxis = mds.get('\\rmaxis').data()
            zmaxis = mds.get('\\zmaxis').data()
            
            # Limiter data (optional)
            try:
                lim_data = mds.get('\\lim').data()
                limiter_r = lim_data[:, 0]
                limiter_z = lim_data[:, 1]
            except MdsException:
                limiter_r = None
                limiter_z = None
            
            mds.closeTree(efit_tree, shot_number)
            
            return EFITData2D(
                time_arr, r_grid, z_grid, psirz, simag, sibry,
                bdry_r, bdry_z, nbdry, limiter_r, limiter_z,
                rmaxis, zmaxis
            )
            
        except Exception as e:
            raise RuntimeError(f"Failed to load 2D EFIT data for shot {shot_number} from {efit_tree}: {str(e)}")
    
    @staticmethod
    def _map_midplane(r_grid, z_grid, psirz, simag, sibry, qpsi):
        """Midplane (Z=0) psi_n, rho_pol, rho_tor vs R for all time slices.

        Returns three (n_time, n_R) arrays. HFS points (where psi_n decreases
        with R, i.e. inboard of the axis) are given a negative sign.
        """
        psi_n = midplane_psi_n(r_grid, z_grid, psirz, simag, sibry)
        with np.errstate(invalid='ignore'):
            rho_pol = np.sqrt(psi_n)
        rho_tor = interp_uniform_rows(psi_n, rho_tor_from_qpsi(qpsi))

        # Handle HFS (High Field Side): psi_n[i] < psi_n[i-1]
        sign = np.ones_like(psi_n)
        with np.errstate(invalid='ignore'):
            sign[:, 1:][psi_n[:, 1:] < psi_n[:, :-1]] = -1.0
        return psi_n * sign, rho_pol * sign, rho_tor * sign