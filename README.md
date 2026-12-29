# amber2gaussian
A tool to convert AMBER trajectories into Gaussian inputs.

# Installation
It requires Python3 and `ParmEd` (`pip install ParmEd`). Keep `amber2gaussian.py` and `elementnames.py` in the same folder.

For convenience, add that folder to `$PATH`. Otherwise, run the script as `python /path/to/amber2gaussian.py`. If ParmEd is installed in a conda or virtual environment, activate it first.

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
- If `job_type` is `oniom`, the option `high_level_mask` defines which atoms go into the high level Gaussian layer (the remaining atoms go into the low level layer). If `job_type` is `regular`, this option defines which atoms are included in the calculation. If `job_type` is `eet`, it is ignored, and the fragment masks are used instead (see `fragments` below). Default value is `@*`.
- The option `job_top` is the text file with the start of the Gaussian input (Link 0 commands, route section, title, and charges and multiplicities). It is always required. The placeholders `{total_charge}` and `{qm_charge}` are replaced by the charges, rounded to integers, of all the atoms in `mask` and of those among them that are in the QM region. For example, the last line can be `{total_charge} 1 {qm_charge} 1 {qm_charge} 1` in an ONIOM calculation with singlet states.
- The option `job_bottom` is a text file added after the molecular mechanics parameters extracted from the topology, with any others that Gaussian needs. For example, if the limit of the high level layer cuts a bond, the bond and angle parameters of the hydrogen link atom are not in the topology (its type is `H4` if bonded to an atom of type `C`, and `H` if bonded to one of type `N`). This option is required if `job_type` is `oniom` and no parameters file is given with `-p`, and ignored otherwise.
- The options `waters_from` and `n_waters` add the closest water molecules to the `high_level_mask`: `n_waters` is how many to add, and `waters_from` is a mask with the atoms from which distances are measured (to the closest atom of each water, without considering periodic images). Both must be given. They are selected separately for each frame, among the residues named `WAT`. Any waters included in `waters_from` count towards `n_waters`. These options don't work yet if `job_type` is `eet`.
- If an atom is selected in the `high_level_mask`, but it is connected to other atoms not included there, "capping atoms" are needed in their place. If `job_type` is `eet` or `regular`, those atoms are replaced by hydrogens. If it is `oniom`, they stay in the low level layer, and the information for Gaussian to use hydrogen link atoms is added to them. In both cases the coordinates written are those of the original atom, so with `eet` and `regular` the bonds to the capping hydrogens are too long, and should be corrected or optimized.
- The option `freeze_mask` is used to "freeze" atoms during optimizations (see Gaussian's [freeze code](https://gaussian.com/molspec/)). Default value is `!@*`.
- The option `freeze_capping` determines whether to "freeze" any added capping atom. Default: False.
- The `print_connectivity` accepts either `True` or `False`, and it's used to include (or not) the atom connectivity into the Gaussian file. Default: True.
- The option `use_charges` allows to include [background charge distributions](https://gaussian.com/charge/) (only if `job_type` is `eet` or `regular`). Each atom in `mask` that is not in the QM region is included as a background charge, except those replaced by capping atoms.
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

# Tests
From the main folder, run:
```
python -m unittest discover -s tests
```
