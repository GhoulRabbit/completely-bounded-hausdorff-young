# The completely bounded Hausdorff–Young constant

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 27 December 2026

[Read the PDF directly](https://ghoulrabbit.github.io/completely-bounded-hausdorff-young/paper.pdf) · [Standalone source](paper.tex) · [Checksums](SHA256SUMS)

## Pisier’s question about the Fourier transform

In 2002 Gilles Pisier asked Javier Parcet whether passing to the natural operator space structures preserves the scalar Babenko–Beckner constant on Euclidean space. [Cowling, Martini, Müller and Parcet, Remark 5.5](https://arxiv.org/pdf/1807.04670#page=26) records the question. The completely bounded norm is one. For every interior exponent the second matrix level already gives a strict increase, and the norm remains strictly below one at every finite level.

For example, at p = 4/3 in dimension one the classical constant is about 0.936687. A two-by-two matrix Gaussian gives a ratio above 0.985. Section 5 proves both the example and the result for all interior exponents. Section 6 uses the Nazarov–Jaming uncertainty principle to obtain a quantitative gap at every fixed matrix size.

## Groups, multipliers and the Weyl transform

Sections 3 and 4 prove that restricting the input to any fixed set of positive finite Haar measure still gives completely bounded norm one on every locally compact group. This includes the Weyl transform and twisted regular representations. Multiplication of the input followed by the Fourier transform embeds the algebra of bounded functions completely isometrically into the space of completely bounded maps.

## Verification

Compile the source with XeLaTeX until the cross-references stabilize, using Times New Roman and TeX Gyre Termes Math. The proofs are analytic. The [verification notes](VERIFICATION.md) describe the [two-by-two certificate](two.py), an [independent expansion and sample checks](check_compressions.py) and their [output](checks.txt). The programs use only the Python standard library. This version includes no Lean formalization.

## Problem and version links

[Pisier’s 2002 question to Parcet, recorded in Cowling, Martini, Müller and Parcet, Remark 5.5](https://arxiv.org/pdf/1807.04670#page=26) · [Paper page](https://ghoulrabbit.github.io/completely-bounded-hausdorff-young/) · [Version 1.0](https://github.com/GhoulRabbit/completely-bounded-hausdorff-young/tree/v1.0) · [Citation](CITATION.cff)

Does the completely bounded norm of the Euclidean Fourier transform from Lᵖ to Lᵖ′ equal the Babenko–Beckner constant? For 1 < p < 2, the second matrix level already exceeds the scalar bound. The finite-level gap is bounded below by sin(2π/q) exp(−C_d n²), where q is conjugate to p. The complete norm is one even with arbitrary measurable input support of positive finite Haar measure, also for twisted regular representations and the Weyl transform.

Pisier 问欧氏空间傅里叶变换的完全有界范数是否仍等于经典最优常数。1 < p < 2 时，二阶矩阵就严格超过经典值，任何固定有限阶都严格小于 1，所有阶的上确界恰为 1。任意局部紧群上把输入限制在任意有限正测度集，完全有界范数仍为 1。

Zirun Nie. The completely bounded Hausdorff–Young constant. Preprint, version 1.0, 27 December 2026. https://github.com/GhoulRabbit/completely-bounded-hausdorff-young/tree/v1.0
