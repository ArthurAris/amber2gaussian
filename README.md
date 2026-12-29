# amber2gaussian
A tool to convert AMBER trajectories into Gaussian inputs.

# Installation
It requires Python3 and `ParmEd` (`pip install ParmEd`). For convenience, `amber2gaussian.py` should be added to `$PATH`.

# Usage
```
amber2gaussian.py [topology] [trajectory] [input file] -o [output] -p [parameters file] -f [number of frames]
```

`Topology` and `trajectory` are your Amber files (for instance, system.prmtop and system.nc, respectively). The `input file` is specific for amber2gaussian, and it lets you control some options on how to do the conversion (see below).

The three flags are optional. `Output` sets the name of the created file (to be used as Gaussian input). The format is `<output>.<jobtype>.<frame>.gjf`. Default value for `output` is `amber2gaussian`.

A `parameters file` can be indicated, containing [molecular mechanics](https://gaussian.com/mm/) parameters. If not given, the program extracts the parameters from the topology file.

The `number of frames` flag determines how many frames of the trajectory will be processed (default value: all frames in the trajectory). For example, setting `-f 10` will produce 10 Gaussian input files, using the first 10 structures in the trajectory.


# Options

Each line of the input file sets one option, as `option=value`. Anything after a `#` is a comment, if the `#` is at the start of the line or follows a space.

- The option `job_type` can take the following values: `oniom` (default), `eet`, or `regular`. These reference the type of Gaussian calculation to be performed.
- Atom selection is performed through the `mask` option, using Amber's [atom mask selection syntax](https://amberhub.chpc.utah.edu/atom-mask-selection-syntax/). Default value is `@*`.
- If `job_type` is `oniom`, the option `high_level_mask` defines which atoms go into the high level Gaussian layer (the remaining atoms go into the low level layer). If `job_type` is `eet` or `regular`, this option defines which atoms are included in the calculation. Default value is `@*`.
- The options `waters_from` and `n_waters` add the closest water molecules to the `high_level_mask`: `n_waters` is how many to add, and `waters_from` is a mask with the atoms from which distances are measured (to the closest atom of each water, without considering periodic images). Both must be given. They are selected separately for each frame, among the residues named `WAT`. Any waters included in `waters_from` count towards `n_waters`.
- If an atom is selected in the `high_level_mask`, but it is connected to other atoms not included there, hydrogen "capping atoms" are included in their place in the high level layer.
- The option `freeze_mask` is used to "freeze" atoms during optimizations (see Gaussian's [freeze code](https://gaussian.com/molspec/)). Default value is `!@*`.
- The option `freeze_capping` determines whether to "freeze" any added capping atom. Default: False.
- The `print_connectivity` accepts either `True` or `False`, and it's used to include (or not) the atom connectivity into the Gaussian file. Default: True.
- The option `use_charges` allows to include [background charge distributions](https://gaussian.com/charge/) (only if `job_type` is `eet` or `regular`). Each atom not included in the `high_level_mask` is included as a background charge.
- If `job_type` is `eet`, the option `fragments` must be defined. It should be an integer defining how many fragments are to be included. Then, for each fragment, a `fragment#_mask` option must be included to select the atoms that go into that fragment (replacing "#" by "1", "2", "3", etc. respectively)

# Example
The files included in the example folder (NMA.prmtop and NMA.inpcrd) correspond to an [Amber tutorial](https://ambermd.org/tutorials/advanced/tutorial2/section3.php).

The example input file is as follows:

```
job_type=oniom              # Type of Gaussian calculation
mask=@*                     # Which atoms to include from the Amber files (all of them)
high_level_mask=:1,2        # Which atoms to include in the "high level" region (i.e. QM), two residues here
job_top=top.txt             # Text file detailing the Gaussian Route section
job_bottom=bottom.txt       # Text file appended to the end of the Gaussian input file
```

This particular example is run as:
```
amber2gaussian.py NMA.prmtop NMA.inpcrd input.in
```

The output is a Gaussian input file to run an ONIOM calculation with the structure obtained from the MD. A log file is also saved, storing the parameters with which `amber2gaussian` was ran.
