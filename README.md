# Imaginary multiplicative chaos from Dubédat's electric correlators in the square-grid dimer model

Zenodo: [doi:10.5281/zenodo.24957013](https://doi.org/10.5281/zenodo.24957013) (all versions).

Yitzchak Shmalo

We assume Dubedat's asymptotics for the correlations of the electric field of the square-grid dimer model at separated points, in the complex form stated in his Theorem 24; his proof controls only their modulus. Under this assumption, for the uniform zero-slope dimer model and 0<|s|<1/2, the field delta^{-s^2} exp(2 pi i s h) of the height function h at mesh delta converges in law as a random distribution to whole-plane imaginary Gaussian multiplicative chaos with parameter sqrt(2)|s|, with an independent uniform phase and also with the height pinned at a fixed face. Under the same assumption this identifies, for these charges, the scaling limit of the observable exp(2 pi i s h) in Kenyon's question on the height modulo an integer. The new ingredient is a bound, uniform in the mesh, on the contribution of colliding points; this bound, tightness and the value 2^{-s^2/2} G(1+s) G(1-s) of the normalizing constant, with G the Barnes function, do not use the assumption.

`main.tex` and [`main.pdf`](main.pdf) are the paper. `python3 code/check_normalization.py` computes the Toeplitz correlations, the Barnes-function constant and the Richardson extrapolation quoted in Section 7; its output is `data/normalization.txt`. `code/check_staircases.py` checks the staircase kernel.
