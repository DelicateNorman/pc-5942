# PC-5942 — Exact Lyapunov dimension in explicit regions of the Rabinovich system

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work and checks](log.md) · [Selected timestamped actions](trace/actions.jsonl)

We prove convergence of all forward orbits to equilibria and an exact formula for the global attractor's Lyapunov dimension on an open set. It includes all $r\le1$, a computable interval just above one for every $\sigma,b>0$, and an explicit range of damping pairs valid for arbitrarily large pump. Examples of the latter include all $\sigma=1,b\ge1$ and also $\sigma=11/10,b=2$. In this range the origin gives the sharp answer even when two stable equilibria coexist. The full question, in particular regimes with hidden chaotic attractors, remains open.

This is an analytic proof. To reproduce the diagnostics using Python 3 with SymPy and mpmath, with assertions enabled, run

~~~sh
python3 -B submission/algebra.py
python3 -B submission/spectra.py
~~~

[Exact symbolic checks](algebra.txt) · [Independent numerical checks](spectra.txt). These checks exercise intermediate claims and altered identities. They do not establish dynamical convergence by simulation.

To typeset with Pandoc and pdfLaTeX, run

~~~sh
pandoc submission/proof.md --number-sections -s -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.pdf
~~~

Tools included OpenAI Codex (gpt-6.3-astra high), Python, SymPy, mpmath, Pandoc, pdfLaTeX, Poppler, GitHub tools and web search.
