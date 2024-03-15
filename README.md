# amber2gaussian
A tool to convert AMBER trajectories into Gaussian inputs.

# Installation
It requires Python3 and `ParmEd` (`pip install ParmEd`).

# Usage
```
amber2gaussian.py [topology] [trajectory] [input file]
```

Topology and trajectory are your Amber files (for instance, system.prmtop and system.nc, respectively). The input file is specific for amber2gaussian, and it lets you control some options on how to do the conversion.

# Example
The files included in the example folder (NMA.prmtop and NMA.inpcrd) correspond to an [Amber tutorial](https://ambermd.org/tutorials/advanced/tutorial2/section3.php).

The example input file is as follows:

```
job_type=oniom              # This tells the program which type of Gaussian calculation it is.
mask=@*                     # This selects which atoms to include from  the Amber files (using Amber atom selection syntax). Here, it's all of them.
high_level_mask=:1,2        # This selects which atoms to include in the "high level" region (i.e. QM). Only two residues here.
job_top=top.txt             # This makes reference to a text file in which you can include the Gaussian Route section.
job_bottom=bottom.txt       # This makes reference to a text file that is appended to the end of the Gaussian input file.
```

This particular example is run as:
```
amber2gaussian.py NMA.prmtop NMA.inpcrd input.in
```

# Options

- The option `job_type` can take the following values: `oniom` (default), `eet`, or `regular`. These reference the type of Gaussian calculation to be performed.
- Atom selection is performed through the `mask` option, using Amber's [atom mask selection syntax](https://amberhub.chpc.utah.edu/atom-mask-selection-syntax/). Default value is `@*`.
- If `job_type` is `oniom`, the option `high_level_mask` defines which atoms go into the high level Gaussian layer (the remaining atoms go into the low level layer). If `job_type` is `eet` or `regular`, this option defines which atoms are included in the calculation. Default value is `@*`.
- The option `freeze_mask` is used to "freeze" atoms during optimizations (see Gaussian's [freeze code](https://gaussian.com/molspec/)). Default value is `!@*`.
- The `print_connectivity` accepts either `True` or `False`, and it's used to include (or not) the atom connectivity into the Gaussian file.
- The option `use_charges` allows to include [background charge distributions](https://gaussian.com/charge/) (only if `job_type` is `eet` or `regular`). Each atom not included in the `high_level_mask` is included as a background charge.
- If `job_type` is `eet`, the option `fragments` must be defined. It should be an integer defining how many fragments are to be included. Then, for each fragment, a `fragment#_mask` option must be included to select the atoms that go into that fragment (replacing "#" by "1", "2", "3", etc. respectively)

