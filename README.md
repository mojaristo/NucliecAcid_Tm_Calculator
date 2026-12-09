# Nucleic Acid Tm_Calculator

A desktop app (Python + Tkinter) that estimates the melting temperature (Tm) and
thermodynamic values (ΔH, ΔS, ΔG at 37 °C) of DNA PCR primers from their sequence,
and plots a melting curve.

**Authors**: Kital Lawal and Jayden Kgobe

# Quick Start

## Requirements
Python 3.8 or newer with Tkinter (Tk 8.6).

## How to run
Open a terminal **inside the project folder** (the one containing `main.py`).

Install the one dependency and start the app:
 
```
pip install -r requirements.txt
python main.py
```
**Run the tests (no window needed):** `python -m tests.test_logic`

## Project structure
 
```
main.py              starts the app
tmcalc/              thermodynamics engine (no GUI code)
  sequences.py         cleaning, validation, complement, GC%
  nn_params.py         nearest-neighbor table and salt correction
  thermo.py            ThermoEngine: Tm, ΔH, ΔS, ΔG, pair analysis, melting curve
  models.py            Conditions, PrimerResult, PairResult, HairpinResult
  errors.py            error classes shown to the user
gui/                 Tkinter interface
  app.py, base_tab.py, primer_pair_tab.py, single_tab.py, hairpin_tab.py
  plots.py             matplotlib plot embedded in Tk
  checks.py            primer warnings
  io_utils.py          CSV export
tests/test_logic.py  checks that run without Tkinter
```
## Summary of Method 
Units: temperature in °C, ΔH and ΔG in kcal/mol, ΔS in cal/(mol·K).
 
1. **Nearest-neighbor model.** ΔH and ΔS are the sum over every adjacent base pair using the
   SantaLucia (1998) unified DNA parameters, plus an initiation term for each end of the
   duplex (different for G·C and A·T ends) and a symmetry term for self-complementary
   sequences.
2. **Salt.** The tabulated values are for 1 M NaCl. ΔS is corrected with
   ΔS = ΔS(1 M) + 0.368 × (L − 1) × ln[Na⁺eq] (SantaLucia 1998), where Mg²⁺ is converted to an
   equivalent sodium level with [Na⁺eq] = [Na⁺] + 120 × √([Mg²⁺] − [dNTP]) (von Ahsen et al. 2001).
3. **Melting temperature.** Tm = ΔH × 1000 / (ΔS + R ln C) − 273.15, with R = 1.987 cal/(mol·K).
   C is the primer concentration for self-complementary sequences, and
   (primer − template/2) otherwise.
4. **Free energy.** ΔG37 = ΔH − 310.15 × ΔS / 1000.
5. **Melting curve.** Fraction melted vs temperature from K = exp(−ΔG/RT) and the same C.
6. **Annealing suggestion.** Lower primer Tm minus 5 °C (a common rule of thumb).


