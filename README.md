# CrSBr PL Scout

I work with CrSBr flakes on ridge-patterned substrates. After making a PL map, I usually look through the spectra and decide which places are worth measuring again. Most points are similar; a few have a different peak shape or position. This is my first attempt to make that sorting step less manual.

The PL maps I collected in the lab are subject to data-sharing restrictions, so I cannot upload those measurements to a public GitHub repository. I generated the example spectra here to show how the code works and to let other people run it without access to my lab files. The example is only a check of the workflow; it is not experimental evidence that the method finds unusual CrSBr behaviour reliably.

![Synthetic PL map example](example_results/synthetic_demo.png)

*Generated example, not experimental CrSBr data. The bright row was deliberately added to check whether the program would find it.*

## Try it without any data files

```bash
python -m pip install -r requirements.txt
python strainpl.py demo --out results/demo
```

The command makes a new synthetic map and saves a figure in `results/demo/`. The included picture above was made the same way.

## Use a TDMS mapping file

Copy `manifest.example.csv` and replace its example paths with your own file paths. Each line describes **one map from one flake on one ridge**. Keep that private manifest and the TDMS files outside this repository. Then run:

```bash
python strainpl.py analyse --manifest path/to/private_manifest.csv --out results/my_maps
```

The output includes a map image, `candidates.csv` with points to review, and `inventory.csv` with the number of measured and usable points. If I want to understand why a particular point was included or excluded, I use:

```bash
python strainpl.py explain --manifest path/to/private_manifest.csv --sample 8 --orientation a --point 237
```

The sample number and point above are just examples. Replace them with values from your own manifest and output.

## How I read the results

The program removes a background level, estimates noise, and compares the **shape** of each usable spectrum with a typical spectrum from that map. A larger shape score means “look at this point again.” It does not mean “new phase.” Weak or missing points are not ranked, and changes in PL intensity are shown separately from changes in shape.

My scans go across each row in the same direction. The file names give the grid size. In my manifest, `a`, `45`, and `b` mean strain applied along the CrSBr a axis, at 45 degrees, or along the b axis. They are labels for the ridge direction, not measured strain values.

This version compares points **within a map**, so a whole flake with a different spectrum might still look ordinary to this program. I plan to compare different specimens in a later version. Any flagged point still needs a repeat measurement and checks against focus, substrate background and AFM information.

No experimental spectra are included here. I will only share real measurements after checking that my lab permits it. The code is under the MIT license; a Chinese walkthrough is in `TUTORIAL_zh.md`.
