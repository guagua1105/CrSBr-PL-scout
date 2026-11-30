# CrSBr PL Scout

In my undergraduate project, I put mechanically exfoliated CrSBr on patterned substrates with three ridge directions. I make a separate PL map for each flake and ridge. The awkward part is deciding which pixels are worth measuring again: most spectra look similar, but a few have a different peak shape or position.

The PL maps I collected in the lab are subject to data-sharing restrictions, so I cannot upload those measurements to a public GitHub repository. I generated the example spectra here to show how the code works and to let other people run it without access to my lab files. The example is only a check of the workflow; it is not experimental evidence that the method finds unusual CrSBr behaviour reliably.

I made this small project to help with that first pass. It reads PL maps, sets aside weak signals, and gives me a short list of places to check. I still need to measure and check the suggested places myself.

The first version only compared points within each map. This second version also compares maps from different specimens with the same ridge direction.

![A generated unusual region and a false alarm from background signal](figures/overview.png)

*This figure uses generated spectra, not my experimental data. The dark outline shows the region put into the generator. Yellow pixels are the program's suggestions. In the second row, the suggestion is caused by a simulated background signal.*

## Why three directions?

My substrate has ridges that apply strain along the CrSBr **a** axis, at **45°**, or along the **b** axis. A PL mapping file covers one flake on one ridge, so there can be several maps for the same specimen. I have made the ridge substrates and carried out the exfoliation, dry transfer, PL, Raman and AFM measurements. Different places can respond differently, which is why I care about finding unusual local spectra instead of only looking at an average.

## What the scripts do

- `strainpl.py` looks **within one map**. It puts the measured spectra back on the scan grid, checks whether each point has enough signal, and ranks the unusual spectral shapes. The scan is assumed to go in the same direction on every row.
- `cross_sample.py` looks **across specimens**. It compares maps with the same ridge direction against specimens that I have already marked as ordinary. It asks for a small connected area of unusual pixels, rather than trusting one isolated point.
- The included example is entirely synthetic. It has three deliberately unusual regions and one region with a simulated background signal. That background region is also flagged, which is why I need to check candidates experimentally.

This is a simple reference-and-threshold method. It is **not** a neural network, an automated microscope, or a tool that identifies a new phase.

## Try the example

With Python installed, run these commands from the repository folder:

```bash
python -m pip install -r requirements.txt
python cross_sample.py benchmark --seed 2026 --out results/synthetic
```

Open `results/synthetic/benchmark.png` to see the generated labels next to the suggested regions. `sample_comparison.csv` lists the held-out maps in score order, and `false_positives.csv` lists suggested pixels that were not generated as unusual material regions. The same seed should reproduce the example in `examples/synthetic/`.

For a quick single-map picture without a TDMS file:

```bash
python strainpl.py demo --out results/single_map
```

## Using my own TDMS maps

I keep the experimental files outside this public repository. `manifest.example.csv` shows the columns needed to list them. One row means one map. After making a **private** manifest with the right paths:

```bash
python strainpl.py analyse --manifest path/to/private_manifest.csv --out results/my_maps
```

For the across-specimen comparison, the reference IDs must be specimens I have checked independently. The following IDs are only an example:

```bash
python cross_sample.py compare --manifest path/to/private_manifest.csv --reference-samples 1 4 8 --out results/my_comparison
```

The current comparison expects maps of the same ridge direction to have the same wavelength axis. `a`, `45` and `b` describe the **direction of applied strain**, not a measured strain value. The program does not infer strain from the filename.

## What I would check next

The synthetic example finds all three regions I put in, but it also makes false suggestions from a background signal. On real samples I would revisit those positions, compare with AFM and neighbouring spectra, and check focus, laser power and substrate background. I would only report detection performance after marking real normal, unusual and artifact regions by hand and testing on whole specimens that were not used as references.

This is also the part of the problem that interests me for future autonomous microscopy: choosing useful places to measure next while keeping track of uncertainty and experimental artifacts.

## Folder guide

```text
crsbr-pl-scout/
├── README.md                 start here
├── figures/overview.png      homepage figure, generated data
├── cross_sample.py           compare specimens; generate the example
├── strainpl.py               inspect individual TDMS maps
├── make_cover.py             redraw the homepage figure
├── manifest.example.csv      example input list, no private paths
├── examples/synthetic/       generated labels, results and error cases
├── docs/                     Chinese walkthroughs
├── requirements.txt          Python packages
└── LICENSE                   MIT license
```

