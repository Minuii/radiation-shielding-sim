# add Compton scattering (Klein-Nishina) to the shield simulation
#
# Before, any hit removed the photon. Now when a photon hits an electron it
# bounces off at a new angle with less energy, and it can still get through
# the shield. So more photons get through than Beer-Lambert says.
#
# We follow each photon one at a time:
#   1. pick a random distance to the next hit
#   2. move the photon
#   3. if it left the shield, record it; otherwise scatter it and repeat

import math
import random
import matplotlib.pyplot as plt

# ---- Constants ----

ELECTRON_MASS = 0.511      # electron rest energy in MeV
R_E = 2.818e-13            # classical electron radius in cm
AVOGADRO = 6.022e23

E_START = 1.0              # photon energy at the start in MeV
E_CUTOFF = 0.05            # below 50 keV the photon is absorbed (photoelectric effect wins there)

# ---- Shields ----

# Z/A = electrons per nucleon, used to work out how many electrons are in each cm^3
names = ["Water", "Aluminium", "Regolith (SiO2)"]
z_over_a_values = [0.5551, 0.4818, 0.4993]   # H2O: 10/18.02, Al: 13/26.98, SiO2: 30/60.08
rho_values = [1.0, 2.699, 2.65]              # density in g/cm^3

N = 20000                  # photons per thickness (each photon is tracked step by step, so this is slower)
thicknesses = [1, 5, 10, 20, 30]  # cm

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


# ---- Simulation ----

def run_photon(thickness, electron_density):
    # Follows one photon. Returns "through", "uncollided" or "stopped".
    z = 0.0        # depth in the shield (cm)
    w = 1.0        # direction: cos of angle to the shield's normal (1 = straight in)
    E = E_START
    scattered = False

    while True:
        mu = electron_density * kn_cross_section(E)   # attenuation coefficient at this energy
        distance = random.expovariate(mu)              # random distance to the next hit
        z = z + distance * w

        if z >= thickness:
            if scattered:
                return "through"
            return "uncollided"
        if z < 0:
            return "stopped"   # bounced back out the front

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
    mu_start = electron_density * kn_cross_section(E_START)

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
            result = run_photon(x, electron_density)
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
plt.savefig("figures/day3_compton.png")
plt.show()
