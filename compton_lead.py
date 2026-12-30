# add lead, with photoelectric absorption, to the Compton simulation
#
# Before, a hit always scattered the photon. Lead also absorbs photons completely
# (photoelectric effect), especially at low energy. So at each hit we now pick
# at random between absorption and scattering, weighted by how likely each one is.
#
# We follow each photon one at a time:
#   1. pick a random distance to the next hit
#   2. move the photon
#   3. if it left the shield, record it; otherwise absorb it or scatter it and repeat

import math
import random
import numpy as np
import matplotlib.pyplot as plt

# ---- Constants ----

ELECTRON_MASS = 0.511      # electron rest energy in MeV
R_E = 2.818e-13            # classical electron radius in cm
AVOGADRO = 6.022e23

E_START = 1.0              # photon energy at the start in MeV
E_CUTOFF = 0.05            # below 50 keV the photon is absorbed (photoelectric effect wins there)

# ---- Shields ----

# Z/A = electrons per nucleon, used to work out how many electrons are in each cm^3
names = ["Water", "Aluminium", "Regolith (SiO2)", "Lead"]
z_over_a_values = [0.5551, 0.4818, 0.4993, 0.3958]   # H2O: 10/18.02, Al: 13/26.98, SiO2: 30/60.08, Pb: 82/207.2
rho_values = [1.0, 2.699, 2.65, 11.35]       # density in g/cm^3

N = 20000                  # photons per thickness (each photon is tracked step by step, so this is slower)
thickness_lists = [[1, 5, 10, 20, 30]] * 3 + [[1, 2, 5, 10]]  # cm (lead stops far more per cm)

# Photoelectric absorption in lead (NIST XCOM), cm^2/g. The jump at 0.088 MeV is the K-edge.
# Left out for the three light shields: it is tiny at 1 MeV, but it does matter for
# aluminium and regolith near 50-100 keV, so their totals may be slightly too high.
PE_ENERGY = [0.05, 0.06, 0.08, 0.088, 0.0881, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]  # MeV
PE_LEAD = [7.292, 4.432, 2.012, 1.547, 7.321, 5.237, 1.815, 0.8464, 0.293, 0.1417, 0.08257, 0.05406, 0.02871, 0.0181]
LOG_E = np.log(PE_ENERGY)
LOG_PE = np.log(PE_LEAD)

random.seed(1)


# ---- Klein-Nishina formulas ----

def kn_cross_section(E):
    # Total Compton cross section for one electron (cm^2), Klein-Nishina formula
    k = E / ELECTRON_MASS
    a = (1 + k) / k**2 * (2 * (1 + k) / (1 + 2 * k) - math.log(1 + 2 * k) / k)
    b = math.log(1 + 2 * k) / (2 * k)
    c = (1 + 3 * k) / (1 + 2 * k)**2
    return 2 * math.pi * R_E**2 * (a + b - c)


def sample_scatter_angle(E):
    # Pick cos(theta) for a Compton scatter using rejection sampling:
    # guess a random angle, keep it with probability proportional to Klein-Nishina.
    k = E / ELECTRON_MASS
    while True:
        cos_t = random.uniform(-1, 1)
        p = 1 / (1 + k * (1 - cos_t))          # E_new / E_old
        kn = p**2 * (p + 1 / p - (1 - cos_t**2))  # Klein-Nishina shape, biggest value is 2 (at cos_t = 1)
        if random.uniform(0, 2) < kn:
            return cos_t, p


def photoelectric_lead(E):
    # Read between the table points on a log-log scale (cm^2/g)
    return math.exp(np.interp(math.log(E), LOG_E, LOG_PE))


# ---- Simulation ----

def run_photon(thickness, electron_density, pe_density):
    # Follows one photon. Returns "through", "uncollided" or "stopped".
    # pe_density = density if the shield has photoelectric absorption, otherwise 0
    z = 0.0        # depth in the shield (cm)
    w = 1.0        # direction: cos of angle to the shield's normal (1 = straight in)
    E = E_START
    scattered = False

    while True:
        mu_compton = electron_density * kn_cross_section(E)
        mu_pe = pe_density * photoelectric_lead(E) if pe_density > 0 else 0
        mu = mu_compton + mu_pe                        # attenuation coefficient at this energy
        distance = random.expovariate(mu)              # random distance to the next hit
        z = z + distance * w

        if z >= thickness:
            if scattered:
                return "through"
            return "uncollided"
        if z < 0:
            return "stopped"   # bounced back out the front
        if mu_pe > 0 and random.random() < mu_pe / mu:
            return "stopped"   # photoelectric absorption

        # Compton scatter: new energy and new direction
        cos_t, p = sample_scatter_angle(E)
        E = E * p
        if E < E_CUTOFF:
            return "stopped"   # absorbed

        phi = random.uniform(0, 2 * math.pi)
        sin_t = math.sqrt(1 - cos_t**2)
        w = w * cos_t + math.sqrt(max(0, 1 - w**2)) * sin_t * math.cos(phi)
        scattered = True


for i in range(len(names)):
    name = names[i]
    electron_density = rho_values[i] * AVOGADRO * z_over_a_values[i]   # electrons per cm^3
    pe_density = rho_values[i] if name == "Lead" else 0
    thicknesses = thickness_lists[i]
    mu_start = electron_density * kn_cross_section(E_START) + pe_density * photoelectric_lead(E_START)

    total_results = []      # uncollided + scattered photons that got through
    total_errors = []
    uncollided_results = []

    print()
    print(name, "- mu at 1 MeV =", round(mu_start, 4), "per cm")
    print("x (cm) | uncollided | Beer-Lambert | z | total through | buildup")

    for x in thicknesses:
        uncollided = 0
        through = 0
        for n in range(N):
            result = run_photon(x, electron_density, pe_density)
            if result == "uncollided":
                uncollided = uncollided + 1
            elif result == "through":
                through = through + 1

        f_uncollided = uncollided / N
        f_total = (uncollided + through) / N
        exact = math.exp(-mu_start * x)

        # Check: photons that never hit anything must still follow Beer-Lambert
        error = math.sqrt(f_uncollided * (1 - f_uncollided) / N)
        z_score = (f_uncollided - exact) / error if error > 0 else 0

        # Buildup factor = all photons through / uncollided photons through (always >= 1)
        buildup = f_total / exact

        total_results.append(f_total)
        total_errors.append(math.sqrt(f_total * (1 - f_total) / N))
        uncollided_results.append(exact)

        print(x, "|", round(f_uncollided, 4), "|", round(exact, 4), "|", round(z_score, 2), "|",
              round(f_total, 4), "|", round(buildup, 2))

    line = plt.plot(thicknesses, uncollided_results, "--")
    plt.errorbar(thicknesses, total_results, yerr=total_errors, fmt="o-", capsize=3,
                 color=line[0].get_color(), label=name)


# ---- Plot ----

plt.yscale("log")
plt.xlabel("Shield thickness (cm)")
plt.ylabel("Fraction of photons that get through")
plt.title("1 MeV gamma rays: with scattering (dots) vs Beer-Lambert (dashed)")
plt.legend()
plt.savefig("figures/4_lead.png")
plt.show()