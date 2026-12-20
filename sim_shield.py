#1: Monte Carlo simulation of gamma rays going through a water shield
#To check: the result should match Beer-Lambert, I = I0 * exp(-mu * x)

import numpy as np
import matplotlib.pyplot as plt

# ---- Settings ----

# Water at 1 MeV (mass attenuation coefficient from NIST XCOM)
mu_rho = 0.07072   # cm^2/g
rho = 1.0          # density of water in g/cm^3
mu = mu_rho * rho  # linear attenuation coefficient in 1/cm

N = 1000000        # number of photons for each thickness
thicknesses = [0, 5, 10, 20, 30, 50, 75, 100]  #thicknesses in cm

np.random.seed(1)  # same random numbers every run, so results can be repeated


# ---- Simulation ----

sim_results = []   # fraction of photons that got through (simulation)
error_bars = []    # uncertainty on each simulation result
exact_results = [] # Beer-Lambert answer

print("Water, 1 MeV, mu =", mu, "per cm")
print("x (cm) | simulation | error | Beer-Lambert | z")

for x in thicknesses:
    # Each photon travels a random distance before it hits something. This distance follows an exponential distribution with average 1/mu.
    distances = np.random.exponential(1 / mu, N)

    # A photon gets through if it travels further than the shield is thick
    photons_through = np.sum(distances > x)
    fraction = photons_through / N

    # Error bar: each photon either gets through or not (binomial statistics)
    error = np.sqrt(fraction * (1 - fraction) / N)

    # Exact answer from Beer-Lambert
    exact = np.exp(-mu * x)

    # z = how many error bars the simulation is away from the exact answer
    if error > 0:
        z = (fraction - exact) / error
    else:
        z = 0

    sim_results.append(fraction)
    error_bars.append(error)
    exact_results.append(exact)

    print(x, "|", round(fraction, 6), "|", round(error, 6), "|", round(exact, 6), "|", round(z, 2))

# checking if the simulation is correct, z should be between  +-3


# ---- Plot ----

x_line = np.linspace(0, 100, 200)
y_line = np.exp(-mu * x_line)

plt.plot(x_line, y_line, label="Beer-Lambert")
plt.errorbar(thicknesses, sim_results, yerr=error_bars, fmt="o", capsize=3, label="Simulation")
plt.yscale("log")  # log scale makes the exponential a straight line
plt.xlabel("Water thickness (cm)")
plt.ylabel("Fraction of photons that get through")
plt.title("1 MeV gamma rays through water")
plt.legend()
plt.savefig("figures/day1_beer_lambert.png")
plt.show()
