# Bounded shares for regular staircase secret sharing

If a coalition has $a,b$ participants of two types, the access rule is

$$\lfloor a/w\rfloor+\lfloor b/h\rfloor\ge L.$$

The manuscript constructs a perfect linear scheme for a one-field-symbol secret. The two types receive **$h$** and **$w$** field symbols per participant, respectively, for every $L$. It gives a formula for each coalition's observation rank, translated staircases and extensions to more classes.

[Manuscript](staircase-sharing.pdf) · [Main LaTeX file](staircase-sharing.tex) · [Worked example](two_by_two_demo.py)

For $w=h=2$ and $L=3$, the example reconstructs from class counts $(2,4)$ or $(4,2)$. With $(3,3)$, all 29 secrets in the example field are compatible with exactly the same observed shares. Run `python3 two_by_two_demo.py` and `python3 check_rank.py`. Compile the paper with two runs of `pdflatex staircase-sharing.tex` in this directory.

Regular bipartite access structures, special staircase constructions and entropy bounds were studied earlier. The point of comparison here is the explicit share bound for **arbitrary staircase length with both step sizes fixed**, including $w,h>1$. [Gyarmati](https://doi.org/10.1007/s10623-023-01187-8) · [Csirmaz, Matúš and Padró](https://doi.org/10.1016/j.disc.2024.113909)

These are research notes developed with OpenAI ChatGPT/Codex. The mathematical arguments and finite computations are provided for independent review.
