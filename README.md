README

# Computational code for tensor product of tilting modules for U_q(g) for g of type G_2.

This repository contains the python code used to perform the symbolic and
numerical computations appearing in the paper

    " A NON-SEMISIMPLE WITT CLASS"
    by Victor Ostrik and Alexandra Utiralova

We are interested in computing fusion rules in abelian envelope C of the quotient category Tilt_q(g)/I 
of Tilt_q(g) by the tensor ideal I corresponding to the subregular cell.

The script computes:
- The expression of classes of tilting modules [T(w)] in the Grothendieck ring [C] 
in terms of classes of fundamental representations [T(1,0)] and [T(0,1)].
- Frobenius–Perron dimensions of objects in C and of the category itself.
- Matrices of multiplication by classes of simple and projective objects in [C].
- Frobenius-Perron dimensions of simple objects in the principal block of the de-equivariantization D of C.
- Possible FP dimensions of commutative exact algebras in the principal block of D.

All computational results in the paper can be reproduced using this code.

---

## Requirements

Python 3.13+ recommended.


Main packages:
- sympy
- numpy

---

## How to run

Run the main computation:

python Non-semisimple-Witt-class.py

This prints the computational results used in the paper.

---

## Repository structure

Non-semisimple-Witt-class.py      main script used for the paper  
Non-semisimple-Witt-class.ipnb    Jupyter notebook with the same code  
README.md

---

## Reproducibility

The code was tested with:

sympy==1.13.3  
numpy==2.1.3  

Using these versions ensures identical outputs.

---

## Citation

If you use this code, please cite the associated paper.

---

## Authors

Victor Ostrik, Alexandra Utiralova

