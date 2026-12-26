<p align="center"><img src=".github/icon.svg" width="96" height="96" alt="Heredity-CS50AI icon"></p>

<div align="center">

# Heredity

**An AI that assesses the likelihood that a person will have a particular genetic trait.**

</div>

Coursework: the *Heredity* project of Harvard's [CS50 AI](https://cs50.harvard.edu/ai/).

## How it works

It reads a family tree from a CSV file, tries every combination of who carries the gene and shows the trait, adds up the joint probabilities and normalizes them.

## Known limitation

For people with listed parents, `joint_probability` uses only the father's genes and leaves out the trait probability, so their results are wrong.

## How to run

```sh
python heredity.py data/family0.csv
```

## Credits

- Course starter code: the probability table, `main`, `load_data`, `powerset` and the files in `data/`.
- Mine: `joint_probability`, `update`, `normalize` and the two gene helpers.
