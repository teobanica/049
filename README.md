# Universal models for discrete group duals

Computational checks accompanying the paper. Run the scripts from this folder using Python 3.10 or later. The subgroup heights script also uses NumPy (install with `python3 -m pip install numpy`).

```sh
python3 freeproducts.py
python3 subgroup_heights.py
python3 dual_components.py
python3 cohomology_rings.py
python3 incidence_volumes.py
```

The matching `*-output.txt` files contain the expected outputs. For another finite group, see the restriction-data format in the opening docstring of `dual_components.py`.

The incidence volume script checks the new obstruction in Section 12 at heights one and two by exact circle localization and a Sturm count. It uses only the Python standard library.
