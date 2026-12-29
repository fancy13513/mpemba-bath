# Supplementary computational material

For “Spectral threshold and minimum number of levels for a strong Markovian Mpemba effect”.

The scripts use the Python standard library. Tested with Python 3.14.7. Run from the extracted directory.

~~~sh
python -I -S -B independent.py
python -I -S -B stress.py
python -I -S -B -X utf8 four.py
python -I -S -B four.py --csv
python -I -S -B -X utf8 relaxation.py
python -I -S -B relaxation.py --csv
~~~

The first program encloses the nonstationary eigenvalues by exact determinant tests, evaluates an adjugate column by rational intervals and bounds the derivative of the nonbath root polynomial. Its interval endpoints for z are rational. Only printed decimal values are rounded. Compare with independent.txt. No numerical diagonalization is used in that certificate.

The second program performs sampled diagnostics of the inequalities, the small-cutoff limit and the four-level splitting. Compare with stress.txt. Floating point residuals may vary across platforms. These checks do not prove the general theorems.

The remaining programs use spectrum.py to generate the two SVG figures and the corresponding four.csv and curves.csv files. Each program writes either the plot or, with --csv, its samples to standard output. The column d selects the integer parameter in Eq. (24). In four.csv the two ordinates are the reduced Gibbs projections with the three lowest levels and with all four levels. In curves.csv they are the Pearson distances for the farther and nearer starts. No experimental measurements are used.
