"""Extract the outboard heat-channel control volume in the DIV1D replication package.

Supply Data/SOLPS/TCV150691.mat from the published archive. NumPy and SciPy
are used only to prepare the small checked-in fixture.
"""

import argparse
import hashlib
import math
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.io import loadmat


SOURCE_SHA256 = "8a9c318daa9db49ee9a02e16167aa6808e7af0d91241dd69e2832d9c4fdf1488"
DATASET = "https://doi.org/10.5281/zenodo.10208541"
PAPER = "https://doi.org/10.1088/1361-6587/ad2e37"
ADAS = "https://open.adas.ac.uk/element/c"
POTENTIALS = "https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=C&units=1"
AMJUEL_SOURCE = ("https://github.com/iterorganization/EIRENE/blob/"
                 "97ceb4b329f1816b0b73ec44e57284c9707a5eb8/Database/AMdata/amjuel.tex")
AMJUEL_SHA256 = "4925364802cd5506754d4bba36f41edf01b0e55508ee2aebdd63b3712d3fba60"
EV = 1.602176634e-19
KB = 1.380649e-23
HYDROGEN_IONIZATION_EV = 13.6
CARBON_IONIZATION_EV = [11.260288, 24.383143, 47.88778, 64.49352, 392.09056, 489.99320779]


def adf11(path):
    header, *blocks = re.split(r"(?m)^-+.*\bZ1\s*=.*\n", path.read_text(encoding="ascii"))
    charge, n_density, n_temperature = map(int, header.splitlines()[0].split()[:3])
    if charge != 6 or len(blocks) != charge:
        raise ValueError(f"expected six carbon charge transitions in {path.name}")
    grid = np.fromstring(" ".join(header.splitlines()[2:]), sep=" ")
    density, temperature = grid[:n_density], grid[n_density:]
    shape = (n_temperature, n_density)
    log_rates = np.stack([np.array(block.split()[: n_temperature * n_density], float).reshape(shape)
                          for block in blocks], axis=-1)
    return temperature, RegularGridInterpolator((temperature, density), log_rates)


def amjuel_fits(path):
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != AMJUEL_SHA256:
        raise ValueError("AMJUEL source differs from the cited revision")
    sections = re.split(r"\\section\{H\.(\d+)\s*:", source.decode("latin-1"))
    by_number = dict(zip(sections[1::2], sections[2::2]))

    def fit(section, reaction):
        label = re.search(r"Reaction\s+" + re.escape(reaction) + r"\s+\$", by_number[section])
        if label is None:
            raise ValueError(f"missing AMJUEL H.{section} reaction {reaction}")
        block = by_number[section][label.end():].split(r"\begin{verbatim}", 1)[1]
        block = block.split(r"\end{verbatim}", 1)[0]
        rows = [line.split() for line in block.splitlines() if re.match(r"\s*[0-8]\s+[-+\d.]", line)]
        values = np.array([[float(v.replace("D", "E")) for v in row[1:]] for row in rows])
        groups = values.reshape(3, 9, 3)
        if [int(row[0]) for row in rows] != list(range(9)) * 3:
            raise ValueError(f"unexpected AMJUEL H.{section} coefficient order for {reaction}")
        coefficients = np.concatenate(groups, axis=1)

        def evaluate(temperature_eV, density_m3):
            log_rate = np.polynomial.polynomial.polyval2d(
                np.log(temperature_eV), np.log(density_m3 / 1e14), coefficients)
            return 1e-6 * np.exp(log_rate)

        return evaluate

    return (fit("10", "2.1.5"), fit("10", "2.1.8"), fit("4", "2.1.8"), fit("10", "2.2.h2c"))


def extract(path, adas_dir, amjuel_path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("source differs from the published replication member")
    shot = loadmat(path, simplify_cells=True)["shot"]
    if shot["name"] != "TCV150691":
        raise ValueError("expected the TCV150691 SOLPS-ITER case")
    geometry = shot["geom"]
    fields = {key: row["value"] for key, row in shot["data"].items() if "value" in row}
    _, ionization = adf11(adas_dir / "scd96_c.dat")
    _, recombination = adf11(adas_dir / "acd96_c.dat")
    grid, excitation = adf11(adas_dir / "plt96_c.dat")
    _, recombination_power = adf11(adas_dir / "prb96_c.dat")
    potential = EV * np.r_[0.0, HYDROGEN_IONIZATION_EV, 0.0, np.cumsum(CARBON_IONIZATION_EV)]
    atom_cooling, recombination_rad, recombination_rate, molecular_cooling = amjuel_fits(amjuel_path)
    model_inputs = shot["div1d"]["input"]["input"]
    roi = shot["div1d"]["input"]["roi"]["l"]["maxqm"]
    # Both bins in the authors' main heat channel and their inner neighbor.
    first_radial, last_radial = np.unique(roi["inx"]).astype(int) - 1
    inlet = int(np.min(roi["iny"])) - 1
    outlet = fields["fhtx"].shape[0] - 1
    cells = slice(inlet + 1, outlet + 1)

    def normal_area(face, radial_bin):
        adjacent = slice(face, face + 2)
        pitch = abs(geometry["Bp"][adjacent, radial_bin].sum())
        pitch /= geometry["Btot"][adjacent, radial_bin].sum()
        return geometry["sxperp"][face, radial_bin] * pitch

    for radial_bin in range(first_radial - 1, last_radial + 1):
        # SOLPS corner order is lower/lower, upper/lower, lower/upper,
        # upper/upper. The first radial moment gives the toroidal volume.
        order = [0, 1, 3, 2]
        r = geometry["r"][cells, radial_bin][:, order]
        z = geometry["z"][cells, radial_bin][:, order]
        next_r = np.roll(r, -1, axis=1)
        cross = r * np.roll(z, -1, axis=1) - next_r * z
        volume = abs((math.pi / 3) * np.sum((r + next_r) * cross, axis=1))

        inlet_power = fields["fhtx"][inlet, radial_bin]
        outlet_power = fields["fhtx"][outlet, radial_bin]
        side_particles = fields["fnay"][cells, radial_bin - 1] - fields["fnay"][cells, radial_bin]
        inlet_potential = fields["fnax"][inlet, radial_bin] @ potential
        target_potential = fields["fnax"][outlet, radial_bin] @ potential
        side_potential = side_particles.sum(axis=0) @ potential
        target_ion_rate = fields["fnax"][outlet, radial_bin, 1]
        carbon_loss = volume @ fields["totrad_c"][cells, radial_bin].sum(axis=1)
        hydrogenic_radiation = volume @ fields["totrad_h"][cells, radial_bin].sum(axis=1)
        charge_exchange = volume @ fields["rcxhi_correct"][cells, radial_bin]
        radial_power = np.sum(fields["fhty"][cells, radial_bin - 1] - fields["fhty"][cells, radial_bin])
        electron_density = fields["ne"][cells, radial_bin]
        electron_temperature = fields["te"][cells, radial_bin]
        carbon_density = fields["na_correct"][cells, radial_bin, 2:]
        points = np.column_stack((np.log10(electron_temperature), np.log10(electron_density) - 6))
        radiative_rate = (10**excitation(points) * carbon_density[:, :-1]
                          + 10**recombination_power(points) * carbon_density[:, 1:]).sum(axis=1)
        independent_carbon_loss = volume @ (electron_density * radiative_rate * 1e-6)
        local_state = (electron_temperature, electron_density)
        atom_density = fields["dab2"][cells, radial_bin, 0]
        ion_density = fields["na_correct"][cells, radial_bin, 1]
        molecule_density = fields["dmb2"][cells, radial_bin]
        electron_weight = volume * electron_density * EV
        atomic_loss = electron_weight @ (atom_density * atom_cooling(*local_state))
        # The fitted recombination radiation includes the released potential.
        # Remove that contribution when counting the electron thermal sink.
        recombination_cooling = (recombination_rad(*local_state)
                                 - HYDROGEN_IONIZATION_EV * recombination_rate(*local_state))
        recombination_loss = electron_weight @ (ion_density * recombination_cooling)
        molecular_loss = electron_weight @ (molecule_density * molecular_cooling(*local_state))
        upstream_density = fields["ne"][inlet, radial_bin]
        density_slice = np.column_stack((grid, np.full_like(grid, np.log10(upstream_density) - 6)))
        # Local equilibrium fractions follow from zero net flow between
        # neighbouring charge states, with no emissivity data in this fit.
        log_fraction = np.column_stack((np.zeros_like(grid),
            np.cumsum(ionization(density_slice) - recombination(density_slice), axis=1)))
        fraction = 10**(log_fraction - log_fraction.max(axis=1, keepdims=True))
        fraction /= fraction.sum(axis=1, keepdims=True)
        cooling = (10**excitation(density_slice) * fraction[:, :-1]
                   + 10**recombination_power(density_slice) * fraction[:, 1:]).sum(axis=1) * 1e-6
        row = {
            "poloidal_inlet_face": inlet + 1,
            "poloidal_target_face": outlet + 1,
            "radial_bin": radial_bin + 1,
            "inlet_area_m2": normal_area(inlet, radial_bin),
            "target_area_m2": normal_area(outlet, radial_bin),
            "length_m": abs(geometry["dspar"][inlet, radial_bin] - geometry["dspar"][outlet, radial_bin]),
            "parallel_inlet_W": inlet_power,
            "parallel_target_W": outlet_power,
            "net_radial_input_W": radial_power,
            "carbon_radiation_W": carbon_loss,
            "hydrogenic_radiation_W": hydrogenic_radiation,
            "charge_exchange_diagnostic_W": charge_exchange,
            "potential_inlet_W": inlet_potential,
            "potential_target_W": target_potential,
            "potential_net_radial_input_W": side_potential,
            "target_deuterium_ions_s": target_ion_rate,
            "sheath_heat_transmission": float(model_inputs["gam"]),
            "mass_kg": model_inputs["maxqm"]["m"],
            "upstream_electron_density_m3": upstream_density,
            "mean_atomic_deuterium_density_m3": volume @ fields["dab2"][cells, radial_bin, 0] / volume.sum(),
            "volume_carbon_fraction": (volume @ carbon_density.sum(axis=1)) / (volume @ electron_density),
            "target_electron_temperature_eV": fields["te"][outlet, radial_bin],
            "adas_carbon_radiation_W": independent_carbon_loss,
            "amjuel_atomic_ionization_excitation_W": atomic_loss,
            "amjuel_atomic_recombination_electron_W": recombination_loss,
            "amjuel_molecular_destruction_electron_W": molecular_loss,
        }
        if not all(math.isfinite(value) for value in row.values()):
            raise ValueError("non-finite SOLPS-ITER benchmark value")
        yield {**row, "equilibrium_cooling_temperature_K": 10**grid * EV / KB,
               "equilibrium_cooling_W_m3": cooling}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mat", type=Path)
    parser.add_argument("adas", type=Path, help="directory with acd96, scd96, plt96 and prb96 carbon ADF11 files")
    parser.add_argument("amjuel", type=Path, help="amjuel.tex at the cited EIRENE revision")
    args = parser.parse_args()
    print(f'paper = "{PAPER}"')
    print(f'dataset = "{DATASET}"')
    print(f'atomic_source = "{ADAS}"')
    print(f'ionization_potential_source = "{POTENTIALS}"')
    print(f'amjuel_source = "{AMJUEL_SOURCE}"')
    print(f'amjuel_sha256 = "{AMJUEL_SHA256}"')
    print('member = "Data/SOLPS/TCV150691.mat"')
    print(f'member_sha256 = "{SOURCE_SHA256}"')
    for kind in ("acd", "scd", "plt", "prb"):
        name = f"{kind}96_c.dat"
        print(f'{kind}_sha256 = "{hashlib.sha256((args.adas / name).read_bytes()).hexdigest()}"')
    for row in extract(args.mat, args.adas, args.amjuel):
        print("\n[[tube]]")
        for key, value in row.items():
            if isinstance(value, np.ndarray):
                print(f"{key} = [" + ", ".join(f"{x:.16g}" for x in value) + "]")
            else:
                print(f"{key} = {value:.16g}" if not isinstance(value, int) else f"{key} = {value}")


if __name__ == "__main__":
    main()
