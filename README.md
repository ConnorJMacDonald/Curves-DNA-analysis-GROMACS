DNA analysis with Curves+ from GROMACS trajectories

I wanted a way to run Curves+ on lots of MD trajectories without doing every step by hand, and without losing an afternoon to compiler errors each time (the Curves+ source needs a bit of coaxing on modern machines). 
This repo does the whole job: it takes your GROMACS runs, runs Curves+ and Canal, and gives you plots and spreadsheets of the DNA's helical parameters for every base. It also handles DNA with a modified base, such as 8-oxoguanine,which is what I built it for.

it works by 

tpr + xtc  ->  topology  ->  trajectory  ->  Curves+  ->  Canal  ->  plots and CSVs

Getting set up

You'll need macOS or Linux (on Windows, use WSL), [Miniforge](https://github.com/conda-forge/miniforge), and the Curves+ source code. I can't include that last one, so please download it from its authors.

git clone [repo address] && cd [repo]
./install.sh env                              # makes a conda environment called "dna-curves"
conda activate dna-curves
./install.sh build /path/to/curves+_source    # fixes, then builds Cur+ and canal for your machine

## Running it

Put your files in one folder, named like this (each `.xtc` has to come from the `.tpr` with the same name):

```
mysys_1.tpr  mysys_1.xtc
mysys_2.tpr  mysys_2.xtc
```

Open `process.sh` and fill in the settings at the top: the system name, how many repeats you have, where the
folder is, and your modified base. Then run it:

```bash
./process.sh
```
Everything is checked before anything starts, so a missing file 
or tool stops it straight away with a message saying what's wrong.

Got several systems? You can loop over them:

for s in sysA sysB sysC; do sys=$s DATA_DIR=/path/to/data/$s ./process.sh; done

Want to redo only the later steps? Set `STEPS` at the top, for example `STEPS=(curves canal plot)`. Nothing gets
overwritten: earlier results are moved into `old_*` folders first.

What you get

For each repeat, you get the DNA topology and trajectory, the Curves+ output, and a folder of Canal results with 
the time series and histograms for every base.
For the system as a whole, in `mysys_plots/`:
- one figure per base showing how each helical parameter is distributed
- a plot of every parameter along the whole strand
- two CSV files with each base's numbers, pooled over repeats and for each repeat separately
- 
Using a different modified base

Three things are needed:

1. `XX.prep` (or `XX.lib`) and `XX.frcmod` for the base, in this folder. `XX` is the residue name in your tpr.
2. An entry for it in `standard_b.lib`, so Curves+ recognises it. Copy a similar base and rename it. Its
one-letter code is the residue name without the `D`, so `DX` is `X`. Pick a letter that isn't taken.
3. `MOD_RES` (the residue name in your tpr) and `PREP_RES` (the name defined inside the prep file) set in
   `process.sh`.

8-oxoguanine and BPDE are included asworking examples... as they are what I look at...
You can Richard Bryce’s repository of Amber files at http://amber.manchester.ac.uk/ and
look at nucleic acids to see if it is there

If something goes wrong these are the problems I hit myself:

- If you see `Library not loaded ... libgfortran` or `Missing comma between descriptors`, run `./install.sh build` again.
- If you see `canal.f: command not found`, `CANAL_EXE` should be the program `canal`, not the source file.
- If you see `Base lib file missing`, `CURVES_LIB` should point to `standard`, without `_b.lib`.
- If tleap says `Unknown residue`, `PREP_RES` has to match the name inside the `.prep` file.
- If a step fails, its temporary files are kept (`tmp_<sys>_<N>*`), and the logs inside say why.

Still stuck? [Open an issue / email me].

Credit where it's due
This repo is mostly glue. The real work is done by:
- Curves+: Lavery et al., *Nucleic Acids Res.* 2009, 37, 5917; Blanchet et al., *Nucleic Acids Res.* 2011, 39, W68
- Canal: doi:10.1093/nar/gku855
- GROMACS and AmberTools
- force field and 8-oxoG parameter sources from Richard Bryce (http://amber.manchester.ac.uk/)

Please cite them if you use this.

This script was made in house but edited using Claude to try and make it work on other machines. If you have any problems getting it to run feel free to message and ask.

Licence
[Licence] for the scripts here. Curves+ and Canal have their own terms. [Where the library, force field and parameter files came from, and their licences.]
