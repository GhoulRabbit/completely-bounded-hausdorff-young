# Arithmetic checks

Use Python 3.9 or later. The two scripts need only the standard library and do not access the network.

```
python two.py
python check_compressions.py
```

The output is in [checks.txt](checks.txt). Both programs compare rational numbers exactly. The displayed decimal approximations are for reading.

* The program [two.py](two.py) checks all 18 coefficient inequalities for the two intervals in the explicit fourth-power example in Section 5. It recovers the two polynomials by forward differences.
* The program [check_compressions.py](check_compressions.py) computes the same coefficients by direct polynomial multiplication in homogeneous coordinates. It also compares the two compression bounds in Section 2 with the scalar constant for four rational exponents. The reported thresholds refer to the respective formulas. The optimal second-level statement in Section 5 uses different tests.
* For 90 distinct rational orders, the second program expands the original two-by-two matrix powers through degree four in the small parameter and integrates the polynomial terms by Gaussian moments. It uses the first-order minimizing parameter from Section 5. The cubic error in that parameter affects the minimized value only at order six by stationarity.

The finite checks supplement the arguments in the manuscript. In particular, the general perturbation, interpolation, uncertainty and group assertions rely on the proofs in the text.