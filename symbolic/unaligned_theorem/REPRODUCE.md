All commands run from this directory. All generated files remain here. The original
`../../calabi_yau/survey/cy_core.py` and original datasets are read only, with bytecode
generation disabled before import. Python is always invoked with `-I`.

```powershell
python -I '.\reproduce_examples.py'
python -I '.\verify_hessian.py'
python -I '.\family_crosschecks.py'
python -I '.\constructed_family_checks.py'
python -I '.\plot_minimum_region.py'
python -I '.\general_n\validate_derivatives.py'
python -I '.\general_n\random_newton.py' --n 3 --ensemble targeted --attempts 500 --seed 2026110303
python -I '.\general_n\random_newton.py' --n 4 --ensemble targeted --attempts 500 --seed 2026110304
python -I '.\general_n\random_newton.py' --n 3 --ensemble broad --attempts 3000 --seed 2026110313
python -I '.\general_n\random_newton.py' --n 4 --ensemble broad --attempts 3000 --seed 2026110314
python -I '.\general_n\high_precision.py' --n 3 --ensemble targeted
python -I '.\general_n\high_precision.py' --n 4 --ensemble targeted
python -I '.\general_n\high_precision.py' --n 3 --ensemble broad
python -I '.\general_n\high_precision.py' --n 4 --ensemble broad
python -I '.\general_n\validate_original_potential.py'
```

The search commands overwrite their corresponding generated search outputs.
The recorded 70-digit datasets permit subsequent checks without repeating discovery.

`wolfram_checks.wl` contains the Wolfram Language input sequence of the main
calculation. `binary_independent/01_*.wl` through `14_*.wl` are a separate sequence
sharing definitions in numeric order. `general_n/verify_geometry.wl` and
`general_n/verify_counterexample.wl` each start a fresh calculation. The saved
verification JSON files record their decisive outputs. Run each sequence in a
single Wolfram Language session.

The mathematical proof supplies global binary coverage; neither the plotted
mesh nor finite numerical samples are used as a substitute for that proof.
High-precision residuals are consistency checks, not interval existence certificates.
