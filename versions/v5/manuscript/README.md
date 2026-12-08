# Counterexamples and fourfold hexagon constructions

Revision 5, 24 November 2026.

Haobo Ma, ChronoAI Pte Ltd, Singapore; Wenlin Zhang, National University of
Singapore and ChronoAI Pte Ltd, Singapore.

Licensed under Creative Commons Attribution 4.0 International (CC BY 4.0).

## Mathematical content

For every three-qubit pole, the full 75-line perp has contextuality degree
12 and intersects every three-regular ambient isotropic line family in
15 lines. Saniga's pole-pencil refinement removes the 15 lines through
the pole. The remaining 60 lines have degree 12 and meet each classical
hexagon in 12 lines, giving contextuality ratio 1/5.

That 12-line intersection is an optimal violation set on the reduced
geometry but is not a complete violation set on the full geometry.
Section 3.1 gives the proof, including degree preservation after deleting
the pole pencil in every number of qubits at least two. The doily parity
argument is credited to Kleinmann and coauthors; the refinement is
credited to Saniga.

The affine construction is credited to Axel Muller and Metod Saniga.
Its 252 contexts and the reduced four-qubit perp's 252-context support
are distinct fourfold expansions of a classical hexagon. The affine
bounds in the note are 192 <= d_aff <= 252, whereas the reduced
four-qubit perp has exact degree 252.

## Build

Use Tectonic 0.17.0:

```sh
tectonic note.tex
```

Alternatively, with the packages named in the main source:

```sh
pdflatex -interaction=nonstopmode -halt-on-error note.tex
pdflatex -interaction=nonstopmode -halt-on-error note.tex
```

The bibliography is in the main source; there are no external figures.

## Finite calculations

Python 3.10 or later, standard library:

```sh
python3 verify.py > calculated.json
cmp calculated.json verification.json
```

The program runs its three component calculations serially. The perp
component checks all 32,768 two-qubit assignments, signs, parity grids,
sections, all 63 perp negative-line counts and a 19-line configuration.
The affine component checks 135 Fano planes, all 945 affine contexts,
all 128 assignments on each plane, and both 252-context supports.

The pencil component uses binary linear elimination at all 63 poles
of the coordinate classical hexagon. It supplies explicit assignments
whose reduced violation support is the 12-line hexagon intersection
and proves that the corresponding full-perp prescribed-support systems
are inconsistent. These finite results accompany the all-pole written
proof; they are not a classification of classical hexagon embeddings.

## Formal statement

The immutable scientific source is:

https://github.com/the-omega-institute/trureturing/blob/6715a5bea38a03c80f6c4da6de93fea88798f026/D5/S3/Quantum/Contextuality/PerpHyperplaneHexagonContextualityRefutation.lean

Its declaration
`D5.S3.Quantum.Contextuality.PerpHyperplaneHexagonContextualityRefutation.result`
proves the negation of the universal line-family equality using the fixed
IIZ perp, positive degree at most 12, and intersection at least 15.
The exact degrees, general pole-pencil results and affine statements
have the written proofs and finite calculations specified in
`verification-scope.json`.

The source archive contains this README, the main source, metadata,
statement coverage, four Python files, deterministic calculation output,
and a manifest giving each member's byte length and SHA-256.
