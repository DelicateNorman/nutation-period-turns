# Stationary nutation periods of a symmetric top

[18-page note](proof.pdf) · [Markdown source](proof.md) · [Checks and limitations](audit.md) · [Technical excerpts](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

Vary energy at fixed values of the two angular momentum components in the harmonic Lagrange top. With $u=\cos\theta$ the reduced potential is $u+\gamma u^2+A/(1-u)+B/(1+u)$. For positive $A,B,\gamma$ it has exactly one well. Can the nutation period have more than three stationary values of the energy?

- Sections 1–4 bound the count by five with multiplicities.
- Sections 5–6 prove exactly three simple zeros for all sufficiently small positive $A,B$ at each fixed $\gamma>1/2$, and also for $A=B=1/1000$, $\gamma=2$.
- Sections 7–8 give a necessary and sufficient condition for a single maximum in the ordinary gravity case $\gamma=0$. Otherwise the period decreases strictly in that case.
- Section 9 gives a polynomial exclusion test and the references. The unrestricted positive-parameter question remains open.

## Reproduction

The checks used Python 3.12.3 with SymPy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0. Run from this folder.

~~~sh
python -B identity.py
python -B verify.py
python -B audit.py
python -B exclude.py
python -B sturm.py
~~~

- [identity.py](identity.py) verifies the elliptic and ordinary-top identities symbolically and counts the real roots of the example sextic. See [identities.txt](identities.txt).
- [verify.py](verify.py) uses ball arithmetic for the five periods and checks four altered inputs. See [verified.txt](verified.txt).
- [audit.py](audit.py) integrates the original factored period and its derivative directly with mpmath. See [audited.txt](audited.txt).
- [exclude.py](exclude.py) uses [identity.py](identity.py) and a rational lower bound on the minimum energy. It computes sufficient upper bounds on the 343 triples of Section 9. See [excluded.txt](excluded.txt).
- [sturm.py](sturm.py) checks the grid independently using only the standard library. It uses polynomial coefficient arrays and an alternate energy bound. See [sturm.txt](sturm.txt).

To apply the exclusion test to another triple, supply positive rationals in the order $A,B,\gamma$. For example,

~~~sh
python -B exclude.py 1/1000 1/1000 2
~~~

An upper bound of at most three excludes the input as a counterexample. A larger bound leaves that input undecided.

The technical excerpts include exploratory computations and earlier drafts. Use the final programs above for reproduction. To typeset the note with Pandoc and TeX Live, use the [layout](layout.tex) and run

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
