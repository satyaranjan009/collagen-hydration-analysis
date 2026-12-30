# Collagen hydration analysis

VMD Tcl procedures for measuring the structure and dynamics of water at a
collagen triple-helix surface: residence times, hydrogen-bond lifetimes,
single-water bridges between backbone carbonyls, second-shell occupancy and
radius of gyration.

These are the analysis scripts behind:

> Biswal, S.; Agmon, N. *Collagen Structured Hydration.*
> **Biomolecules** 2023, 13(12), 1744. <https://doi.org/10.3390/biom13121744>

The simulations analysed were `[(PPG)10]3` and `[(POG)10]3` triple helices
(PDB `1K6F`) in TIP4P/2005 water with the AMBER14SB force field, run in
GROMACS at 100, 250 and 300 K.

## What each script does

| Script | Procedure | Measures |
| --- | --- | --- |
| `residence_time_distribution.tcl` | `residence-d` | Residence time of the closest water on a single site, and its distribution |
| `hbond_lifetime_distribution.tcl` | `hbond-d` | Hydrogen-bond lifetime between a site and a selection, and its distribution |
| `carbonyl_water_bridge.tcl` | `neighbors` | Carbonyl oxygens bridged by one first-shell water |
| `second_shell_water.tcl` | `neighbors` | Second-shell water molecules around a selection |
| `radius_of_gyration_mass_weighted.tcl` | `radius_of_gyration` | Radius of gyration, distances mass-weighted |
| `radius_of_gyration.tcl` | `gyration` | Radius of gyration, unweighted |

The two radius-of-gyration scripts are the ones numbered S9 and S10 in the
paper's supplementary material.

## Requirements

VMD, with a trajectory loaded as the top molecule. Nothing else. Each file
defines one procedure in the VMD Tcl console and the procedures are
independent of each other.

## Use

Load a trajectory in VMD, source a script, then call its procedure. The
arguments are selection strings in VMD syntax, so any site or solvent
definition can be substituted.

```tcl
source residence_time_distribution.tcl
residence-d "resid 6 and name O" \
            "water and name OW and within 3.5 of resid 6" \
            "res.out" 200 20 "dist.out"
```

```tcl
source hbond_lifetime_distribution.tcl
hbond-d "same residue as resname SOL and within 3 of (resid 3 and name O)" \
        "same residue as resname SOL and within 3 of (resid 4 and name O)" \
        "hbond.dat" 200 20 "hbond_dist.dat"
```

```tcl
source second_shell_water.tcl
neighbors "protein and name O" "second_shell_300K.out"
```

```tcl
source radius_of_gyration.tcl
gyration "protein"
```

Residence and lifetime results are reported in frames, so multiply by the
trajectory's saving interval to get a time. When averaging over several
trajectories, pass the same maximum and bin count to every run, or the
distributions will not be comparable.

A replacement lasting a single frame is treated as noise and ignored, in both
the residence and the hydrogen-bond procedures. This matters: without it,
every brief excursion of a water molecule is counted as the end of one event
and the start of another, and mean residence times come out far too short.

## Scope

This repository holds the final working version of each distinct analysis.
Development iterations, scripts belonging to later projects, and third-party
VMD and PyMOL tools used alongside these are not included.

One change was made for release. In the working copies the `hbond1` helper and
the `hbond-d` procedure that calls it sat in separate files, so neither ran on
its own. They are now in one file, the helper unaltered, so each script here
can be sourced by itself.

## Authors

Written by Satyaranjan Biswal and Noam Agmon at the Fritz Haber Research
Centre, Hebrew University of Jerusalem, 2022 to 2023. Per-file attribution is
kept in the file headers. The residence-time procedure follows `distance.tcl`
from the VMD tutorial.

## Licence

MIT, see [LICENSE](LICENSE).
