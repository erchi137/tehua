"""Reduce the ENDF/B-VIII.0 Li files identified by the transport library.

Emit TOML blocks for breeding_group_response on stdout. Includes elastic
and triton channels of Li6 only through 4 MeV, and MT51-82 lumps of
Li7. No extrapolation. Input is supplied locally, not distributed here.
"""

import argparse
import io
import sys
import tomllib
import re
import hashlib
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("ENDF format checks require Python assertions")
library = (
    Path(__file__).resolve().parents[1] / "src/l5_neutronics/data/processed/neutron"
)


def sha(v):
    return hashlib.sha256(v).hexdigest()


def matrix(iso, mts, path, f):
    raw = Path(path).read_bytes()
    expected = tomllib.loads((library / (iso + ".toml")).read_text())[
        "source_evaluated_sha256"
    ]
    if sha(raw) != expected:
        raise ValueError(f"{iso}: mismatched evaluation for the processed library")
    rows = raw.decode("latin1").splitlines()

    def section(mt):
        return [r for r in rows if r[70:75] == "33%3d" % mt]

    def indices(r):
        return [int(r[j : j + 11]) for j in range(22, 66, 11)]

    edges = {}
    cov = {}
    members = {}
    for mt in mts:
        if iso == "Li7":
            members[mt] = [i for i in range(51, 83) if indices(section(i)[0])[1] == mt]
        else:
            members[mt] = [mt]
        sec = section(mt)
        j = 1
        for _ in range(indices(sec[0])[3]):
            z, t, nc, ni = indices(sec[j])
            ls, lb, nt, n = indices(sec[j + 1])
            assert z in (0, int(sec[0][66:70])) and nc == 0 and ni == 1 and lb == 5
            h = j + 2 + (nt + 5) // 6
            x = np.array(
                [
                    float(re.sub(r"(?<=\d)([-+]\d+)$", r"e\1", r[i : i + 11].strip()))
                    for r in sec[j + 2 : h]
                    for i in range(0, 66, 11)
                    if r[i : i + 11].strip()
                ]
            )
            assert len(x) == nt
            if ls:
                assert mt == t and ls == 1
                g = np.zeros((n - 1, n - 1))
                g[np.triu_indices(n - 1)] = x[n:]
                g += np.triu(g, 1).T
                edges[mt] = x[:n]
            else:
                assert t > mt
                g = x[n:].reshape(n - 1, n - 1)
            cov[mt, t] = (x[:n], g)
            j = h
        assert j == len(sec)
    cuts = np.cumsum([0] + [len(y) - 1 for y in edges.values()])
    sl = {m: slice(i, j) for m, i, j in zip(mts, cuts, cuts[1:])}
    C = np.zeros((cuts[-1], cuts[-1]))
    for (a, b), (grid, v) in cov.items():

        def take(m):
            # LB=5 cross blocks must be constant on the self-covariance
            # rectangle. Do not silently drop a finer independent cross grid.
            assert set(edges[m]).issubset(set(grid))
            return np.searchsorted(grid, edges[m][:-1], side="right") - 1

        block = v[np.ix_(take(a), take(b))]
        i, j = (np.searchsorted(edges[k], grid[:-1], side="right") - 1 for k in (a, b))
        assert np.array_equal(block[np.ix_(i, j)], v)
        C[sl[a], sl[b]] = block
        C[sl[b], sl[a]] = block.T
    lam, u = np.linalg.eigh(C)
    L = u[:, lam > 0] * np.sqrt(lam[lam > 0])
    assert (
        min(np.diag(C)) >= 0
        and np.linalg.norm(C - L @ L.T, 2) <= max(0.0, -lam.min()) + 1e-10
    )
    print(iso, lam.min(), lam.max(), members, file=sys.stderr)
    if iso == "Li6":
        # MF1/451 restricts the evaluation to 4 MeV. Preserve the original
        # group covariance, but count tracks above the limit as uncovered.
        for bounds in edges.values():
            assert tuple(bounds[-2:]) == (3950000.0, 4050000.0)
            bounds[-1] = 4e6
    for mt in mts:
        print(
            '[[blocks]]\nisotope = "' + iso + '"\nMT =',
            mt,
            "\nmembers =",
            members[mt],
            '\nsource_sha256 = "'
            + sha(raw)
            + '"\nfactor_basis_sha256 = "'
            + sha(L.tobytes())
            + '"',
            file=f,
        )
        print(
            "negative_radius =",
            float(max(0.0, -lam.min())),
            "\nedges_eV =",
            edges[mt].tolist(),
            "\nfactor =",
            L[sl[mt]].tolist(),
            file=f,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("li6", type=Path)
    parser.add_argument("li7", type=Path)
    args = parser.parse_args()
    stream = io.StringIO()
    matrix("Li6", [2, 105], args.li6, stream)
    matrix("Li7", list(range(852, 860)), args.li7, stream)
    sys.stdout.write(stream.getvalue())
