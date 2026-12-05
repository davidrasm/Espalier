# Espalier

Espalier is a Python package for working with discordant phylogenetic trees using maximum agreement forests. The package can be used to compute maximum agreement forests, compute subtree-prune-and-regraft (SPR) distances, reconcile discordant trees and reconstruct approximate ancestral recombination graphs (ARGs).

For further information on how to use Espalier, please see the [primer][primer] and [documentation][docs] pages.

[primer]: <https://espalier.readthedocs.io/en/latest/primer.html>
[docs]: <https://espalier.readthedocs.io/en/latest/>

For more information on the algorithms behind Espalier please see:

[Rasmussen, D.A. and Guo, F. Espalier: Efficient tree reconciliation and ARG reconstruction using maximum agreement forests, Systematic Biology, 2023; syad040][paper-ref]

[paper-ref]: <https://doi.org/10.1093/sysbio/syad040>

## Installation and set up

The easiest way to install Espalier is through [pip][pip]:
```
$ pip install Espalier
```

pip will install the other Python packages required by Espalier. 

However, Espalier also requires but is not packaged with RAxML-NG. Instructions for installing RAxML-NG can be found [here][raxml-ng].

Espalier's Python runner prefers RAxML-NG v2 among executables on `PATH`, even
when an older executable appears first. An explicit `raxml_path` takes precedence;
`ESPALIER_RAXML_PATH` sets the project runner's default. The shell's `raxml-ng`
command is not changed. If no v2 executable is found, the runner falls back to the
first executable on `PATH`. Use an absolute v1 path when reproducing older runs.

The existing quick-search default is retained. See
[the v2 benchmark and support diagnostics](docs/raxml_v2_validation_20260914.md)
for the executed comparison and repeatable commands.

For comparisons through ARG reconstruction, see the opt-in
[support-guided ARG benchmark](docs/arg_support_benchmark.md). It compares quick,
adaptive, and adaptive-plus-support ordering under matched search budgets and
records completion, search effort, total runtime, and synthetic event accuracy.

Simulation workflows require the optional simulation extra:
```
$ pip install "Espalier[simulation]"
```


If Espalier was installed correctly, the command
```
$ espalier --help
```

should return the options for Espalier's command line interface.

[pip]: <https://pypi.org/project/pip/>
[raxml-ng]: <https://github.com/amkozlov/raxml-ng>
