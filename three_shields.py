# Day 2: Monte Carlo simulation of gamma rays through three different shields
# Shields: water, aluminium, and moon regolith (modelled as SiO2)
# Check: each one should match Beer-Lambert, I = I0 * exp(-mu * x)

import numpy as np
import matplotlib.pyplot as plt

# ---- Settings ----

# Values at 1 MeV. mu_rho is the mass attenuation coefficient from NIST XCOM (cm^2/g)
# and rho is the density (g/cm^3).
names = ["Water", "Aluminium", "Regolith (SiO2)"]
mu_rho_values = [0.07072, 0.06146, 0.06367]
rho_values = [1.0, 2.699, 2.65]  # regolith uses solid quartz density, loose soil is about 1.5

N = 1000000        # number of photons for each thickness
thicknesses = [0, 2, 5, 10, 20, 30, 50, 75, 100]  # thicknesses in cm

np.random.seed(1)  # same random numbers every run


# ---- Simulation and plot ----

x_line = np.linspace(0, 100, 200)

for i in range(len(names)):
    name = names[i]
    mu = mu_rho_values[i] * rho_values[i]  # linear attenuation coefficient in 1/cm

    sim_results = []
    error_bars = []

    print()
    print(name, "- mu =", round(mu, 4), "per cm")
    print("x (cm) | simulation | error | Beer-Lambert | z")

    for x in thicknesses:
        # Random distance each photon travels before it hits something
        distances = np.random.exponential(1 / mu, N)

        # Photons that travel further than the shield get through
        fraction = np.sum(distances > x) / N

        # Error bar from binomial statistics
        error = np.sqrt(fraction * (1 - fraction) / N)

        # Exact answer from Beer-Lambert
        exact = np.exp(-mu * x)

        # How many error bars away from the exact answer (should be between about -3 and 3)
        if error > 0:
            z = (fraction - exact) / error
        else:
            z = 0

        sim_results.append(fraction)
        error_bars.append(error)
        print(x, "|", round(fraction, 6), "|", round(error, 6), "|", round(exact, 6), "|", round(z, 2))

    # Draw the Beer-Lambert line and the simulation points in the same colour
    line = plt.plot(x_line, np.exp(-mu * x_line))
    colour = line[0].get_color()
    plt.errorbar(thicknesses, sim_results, yerr=error_bars, fmt="o", capsize=3, color=colour, label=name)

# Note: at 75-100 cm of aluminium or regolith only 0-3 photons out of 1 million get through,
# so those points are very noisy (a point at 0 doesn't show on the log plot at all).

plt.yscale("log")
plt.ylim(1e-6, 2)
plt.xlabel("Shield thickness (cm)")
plt.ylabel("Fraction of photons that get through")
plt.title("1 MeV gamma rays: simulation (dots) vs Beer-Lambert (lines)")
plt.legend()
plt.savefig("figures/2_three_shields.png")
plt.show()
