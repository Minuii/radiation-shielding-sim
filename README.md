# Radiation shielding simulation

A Monte Carlo simulation of 1 MeV gamma rays passing through three shields: water, aluminium and lunar regolith (modelled as SiO2). It is written in Python, one step at a time, and each step is checked against theory.

**Main result:** the simple Beer-Lambert law says 3.7% of photons get through 20 cm of aluminium. With scattering included, the simulation gives 21.7%, about six times more.

![Photons getting through each shield, with scattering and without](figures/3_compton.png)

## The three steps

| Script | What it does |
|---|---|
| `sim_shield.py` | Sends 1 million photons through water at each thickness and compares the result with Beer-Lambert |
| `three_shields.py` | Repeats this for water, aluminium and regolith |
| `compton.py` | Follows each photon as it scatters, changes direction and loses energy |

In the first two scripts, a photon is removed the first time it hits something. In `compton.py`, it scatters off an electron and can still get through. Scattering angles are sampled from the Klein-Nishina formula.

## Results

Photons getting through 20 cm, from `compton.py` (20,000 photons per point):

| Shield | Beer-Lambert | With scattering | Ratio |
|---|---|---|---|
| Water | 24.4% | 63.2% | 2.6 |
| Aluminium | 3.7% | 21.7% | 5.9 |
| Regolith (SiO2) | 3.5% | 21.3% | 6.2 |

- For the same thickness, aluminium and regolith perform almost the same.
- The thicker the shield, the more Beer-Lambert underestimates the photons getting through.

**Check:** photons that never hit anything should still follow Beer-Lambert. In all three scripts, every point agrees within 3 standard errors.

## Limits

- Gamma rays only. Space radiation is mostly protons and heavier ions, which behave differently.
- It counts photons, not radiation dose. Scattered photons carry less energy, so the extra dose is smaller than the extra photon count.
- Compton scattering is the only interaction simulated. Photons below 50 keV are treated as absorbed.
- Regolith is modelled as solid quartz (2.65 g/cm³). Loose lunar soil is less dense, about 1.5 g/cm³, so it would need to be thicker.
- Each shield is a flat slab, with photons entering straight on.

## Run it

```
pip install numpy matplotlib
python sim_shield.py
python three_shields.py
python compton.py
```

Run the scripts from the main folder. Each one prints a table, shows a plot and saves it in `figures/`.

## Next

- Compare the shields by mass, since mass is what matters for a spacecraft
- Add protons

## Sources

- Attenuation coefficients: NIST XCOM
- Compton scattering: MIT 22.101 lecture notes, lecture 19