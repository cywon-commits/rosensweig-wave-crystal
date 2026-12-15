"""Regression checks of the nonlinear template solver (needs rosensweig_ld, Paper I's solver; skipped otherwise).
N = 12 keeps each test to a few tens of seconds."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
NL = pytest.importorskip('wavecrystal.nonlinear', exc_type=ImportError)

RLD_DATA = Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2] / 'data'
CHI = 0.5
KSTAR = json.loads((RLD_DATA / 'hex_elastic.json').read_text())[str(CHI)]['kstar']
A = NL.A0 / KSTAR


@pytest.fixture(scope='module')
def branch():
    return NL.template_branch(CHI, 12, 10, A, [0.0, 1e-3, 2e-2])


def test_zero_template_is_d6(branch):
    cf, tc, br = branch
    assert abs(br[0]['Theta']) < 1e-10 and np.ptp(br[0]['R']) < 1e-10


def test_c3v_background_reproduces_d6_levels(branch):
    """At Theta = 0 the C3v-sector Bloch problem gives the D6 solver's K levels (rld kpoint data, N = 18 value
    pattern: doublet, singlet, doublet, singlet)."""
    cf, tc, br = branch
    bp = NL.BlochProblemC3v(cf, br[0]['h'], A)
    lam = NL.herm_modes(bp, NL.k_point(A))[0][:6]
    assert abs(lam[1] - lam[0]) < 1e-9 and abs(lam[4] - lam[3]) < 1e-9
    assert lam[2] - lam[1] > 1e-3 and lam[5] - lam[4] > 1e-3


def test_theta_grows_with_template_and_doublets_split(branch):
    cf, tc, br = branch
    K = NL.k_point(A)
    assert 0 < br[1]['Theta'] < br[2]['Theta'] < np.pi / 2
    bp = NL.BlochProblemC3v(cf, br[1]['h'], A)
    lam, z, dh = NL.herm_modes(bp, K)
    lab = np.round(np.angle(NL.c3_eigs(cf, dh[:, :6], K)) / (2 * np.pi / 3)).astype(int)
    assert sorted(lab[:3]) == [-1, 0, 1] and sorted(lab[3:6]) == [-1, 0, 1]
    up = [lam[3 + j] for j in range(3) if lab[3 + j] != 0]
    assert abs(up[1] - up[0]) / br[1]['Theta'] > 0.03        # upper Dirac mass ~ 0.057 Theta at chi = 0.5
