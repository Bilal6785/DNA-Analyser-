# DNA Sequence Analyser

A command-line Python tool for analysing DNA sequences in FASTA files. Built for the BS21010 project.

## What it does

- Loads one or more sequences from a FASTA file and skips invalid ones
- Counts bases and calculates GC content
- Gives the reverse complement
- Translates the sequence to protein (reading frame 1)
- Finds the positions of any motif you type in
- Finds EcoRI, BamHI, HindIII, NotI and SmaI restriction sites
- Plots GC content along the sequence (saved as a PNG)
- Saves a text report for all sequences

## Requirements

- Python 3.8 or newer
- Biopython and matplotlib

```
pip install biopython matplotlib
```

## How to run

```
python dna_analyser.py
```

When asked, type the path to a FASTA file. `sample.fasta` is included for testing. Then choose an option from the menu.

## Bad input

The program does not crash on a missing file, an empty or malformed file, invalid DNA characters, an invalid motif or an incorrect menu choice. It prints a message and asks again.

## Files

| File | Purpose |
| --- | --- |
| dna_analyser.py | The program |
| sample.fasta | Example input with three sequences |
| README.md | These instructions |
