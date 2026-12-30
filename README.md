# Radiation shielding simulation

A Monte Carlo simulation of 1 MeV gamma rays passing through four shields: water, aluminium, lunar regolith (modelled as SiO2) and lead. It is written in Python, one step at a time, and each step is checked against theory.

**Main result:** the simple Beer-Lambert law says 3.7% of photons get through 20 cm of aluminium. With scattering included, the simulation gives 21.7%, about six times more.

![Photons getting through each shield, with scattering and without](figures/3_compton.png)

## The four steps

| Script | What it does |
|---|---|
| `sim_shield.py` | Sends 1 million photons through water at each thickness and compares the result with Beer-Lambert |
| `three_shields.py` | Repeats this for water, aluminium and regolith |
| `compton.py` | Follows each photon as it scatters, changes direction and loses energy |
| `compton_lead.py` | Adds lead, which also absorbs photons through the photoelectric effect |

In the first two scripts, a photon is removed the first time it hits something. In `compton.py`, it scatters off an electron and can still get through. Scattering angles are sampled from the Klein-Nishina formula. In `compton_lead.py`, a photon that hits something in lead is either absorbed or scattered, chosen at random according to how likely each one is at that energy.

## Results

### Scattering

Photons getting through 20 cm, from `compton.py` (20,000 photons per point):

| Shield | Beer-Lambert | With scattering | Ratio |
|---|---|---|---|
| Water | 24.4% | 63.2% | 2.6 |
| Aluminium | 3.7% | 21.7% | 5.9 |
| Regolith (SiO2) | 3.5% | 21.3% | 6.2 |

- For the same thickness, aluminium and regolith perform almost the same.
- The thicker the shield, the more Beer-Lambert underestimates the photons getting through.

### Lead

Photons getting through 5 cm, from `compton_lead.py` (20,000 photons per point):

| Shield | Beer-Lambert | With scattering |
|---|---|---|
| Water | 70.3% | 91.1% |
| Aluminium | 43.7% | 78.9% |
| Regolith (SiO2) | 43.1% | 79.1% |
| Lead | 2.1% | 4.3% |

- Lead stops far more photons for the same thickness. Part of this is because it is much denser, so the same thickness weighs far more.
- Photons lose energy when they scatter, and lead absorbs low-energy photons strongly.

![Lead compared with the other shields](figures/4_lead.png)

**Check:** photons that never hit anything should still follow Beer-Lambert. In all four scripts, every point agrees within 3 standard errors.

## Limits

- Gamma rays only. Space radiation is mostly protons and heavier ions, which behave differently.
- It counts photons, not radiation dose. Scattered photons carry less energy, so the extra dose is smaller than the extra photon count.
- Compton scattering is simulated for every shield, but photoelectric absorption only for lead. It also matters for aluminium and regolith near 50-100 keV, so their results may be slightly too high.
- Coherent scattering and the X-rays lead gives off after absorbing a photon are left out. Photons below 50 keV are treated as absorbed.
- Regolith is modelled as solid quartz (2.65 g/cm³). Loose lunar soil is less dense, about 1.5 g/cm³, so it would need to be thicker.
- Each shield is a flat slab, with photons entering straight on.

## Run it

```
pip install numpy matplotlib
python sim_shield.py
python three_shields.py
python compton.py
python compton_lead.py
```

Run the scripts from the main folder. Each one prints a table, shows a plot and saves it in `figures/`.

## Next

- Compare the shields by mass, since mass is what matters for a spacecraft
- Add protons

## Sources

- Attenuation coefficients and photoelectric data: NIST XCOM
- Compton scattering: MIT 22.101 lecture notes, lecture 19