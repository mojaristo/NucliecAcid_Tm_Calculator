# Nucleic Acid Tm Calculator
Run: `pip install -r requirements.txt` then `python main.py`

- core/ = thermodynamics engine (Person A). GUI only imports from `core.api`.
- gui/  = Tkinter interface (Person B).
- Contract: duplex_tm, hairpin_tm, melting_curve, primer_pair (see core/stubs.py).
