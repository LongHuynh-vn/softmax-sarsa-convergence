<div align="center">

# When does SARSA with a softmax policy converge?

**In every problem, up to an exact discount γ<sub>n</sub>.<br>Above it, there is a problem in which it never does.**

Bao Long Huynh · December 2026

[**Read the paper**](paper/main.pdf) · [Results](#results) · [Why it happens](#why-it-happens) · [Verify](#verify) · [Files](#files)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/ring-dark.svg">
  <img src="assets/ring-light.svg" width="820" alt="Animation of a SARSA simulation. Left: three states on a ring, drawn as discs whose size follows their value. Right: the three values against time. They take turns at being the highest and do not settle.">
</picture>

<sub>SARSA with two actions on a ring of three states. Only one table of values is self-consistent, the one in which all states are equal.<br>It is unstable, and SARSA almost surely never converges. In this run the high value wanders around the ring.</sub>

</div>

SARSA learns action values while it acts by a policy that is computed from these values. So the policy moves together with the values, and it is not clear that anything converges. The paper studies tabular SARSA with a softmax (Boltzmann) policy of fixed temperature and finds the exact discount up to which it always converges.

## Results

Let every state have $n\ge2$ actions, let $\gamma$ be the discount and $\beta$ the inverse temperature. The threshold $\gamma_n$ is the solution of

$$(n-1)\,\frac{1+\gamma}{1-\gamma}=e^{2/\gamma}.$$

<p align="center">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/threshold-dark.svg">
  <img src="assets/threshold-light.svg" width="820" alt="The threshold for the discount against the number n of actions: 0.8335 for 2 actions, 0.7533 for 3, 0.6671 for 5, 0.5718 for 10 and 0.3719 for 100. Up to the curve SARSA converges in every problem. Above it, in some problem it never converges.">
</picture>
</p>

| | Discount | What SARSA does |
|:---:|:---:|---|
| **1** | γ&nbsp;≤&nbsp;γ<sub>n</sub> | **It always converges.** This holds almost surely, in every finite communicating Markov decision process with bounded rewards, at every temperature. The limit does not depend on the start. |
| **2** | γ&nbsp;>&nbsp;γ<sub>n</sub> | **It can fail forever.** There are a process and a temperature for which SARSA almost surely never converges, from any start. The process is a ring with an odd number of states. It has only one self-consistent table, and this table is unstable. |

Part 1 holds for the usual decreasing step sizes. Part 2 holds for the steps h/(m&nbsp;+&nbsp;k<sub>0</sub>)<sup>δ</sup> at the m-th visit of a pair and h/(k&nbsp;+&nbsp;k<sub>0</sub>)<sup>δ</sup> at time k, with 1/2 < δ ≤ 1. It proves a conjecture of Szepesvári (PhD thesis, 1998, p. 88).

**A second threshold, for the temperature.** Let the expected rewards lie in an interval of length R. There is a constant c<sub>n</sub> such that SARSA converges to a single limit if βR/(1 − γ) < c<sub>n</sub>. For every larger value, some processes with discount close to one have several self-consistent tables. For two actions, 3.49 ≤ c<sub>2</sub> ≤ 3.50.

> [!NOTE]
> These are worst-case statements for tables with one value for each state–action pair. The paper gives no rate of convergence and does not say how often the lack of convergence occurs in applications. With steps of order 1/m it is far too slow to be seen in practice. Section 1.1 of the paper describes the earlier work, including non-convergence results for related methods.

## Why it happens

1. **The average can react with the wrong sign.** The value of a state is the average of its action values under the softmax policy. If a bad action starts to look a little better, it is also taken more often. If the action is bad enough, the average goes down.
2. **So neighbours on the ring want to be different.** In every state the agent can stay, which pays 1, or move to the next state, which pays 0. If the next state gets better, the agent moves more often and gives up the reward, and its own state gets worse.
3. **On an odd ring they cannot all be different.** Good, bad, good, and the next state is the first one again. The table with equal values is the only candidate for a limit, and the noise of SARSA drives the values away from it.

Up to the threshold, the discount makes the influence of the next state so small that this overreaction does no harm in any problem.

## Verify

```sh
./verify.sh          # the two proof programs, a few seconds
./verify.sh --pdf    # also rebuilds the paper in a temporary folder
```

The programs need Python 3.10 or newer and only its standard library. The option `--pdf` also needs pdfLaTeX and BibTeX. Set `PYTHON` to select an interpreter. Exit code 0 means that everything passed. To check the files themselves, run `shasum -a 256 -c SHA256SUMS`.

Most of the paper is proved by hand, and the discount threshold does not need a program. Three things rest on `verify.py`: the bounds 3.49 ≤ c<sub>2</sub> ≤ 3.50, the numerical claims about the rings of Example 2, and the decimals of γ<sub>n</sub>. It works with fractions and with intervals of integers that are rounded outward, and every part must also refuse false claims close to the true ones. The lower bound for c<sub>2</sub> is proved a second time by `second_check.py`.

## Files

| Path | Content |
|---|---|
| [`paper/main.pdf`](paper/main.pdf) | the paper, 18 pages |
| [`paper/`](paper) | its LaTeX sources |
| [`code/verify.py`](code/verify.py) | the proof program |
| [`code/second_check.py`](code/second_check.py) | second proof of c<sub>2</sub> ≥ 3.49, with another method and no shared code |
| `code/*_certificate.json` | the data that the two programs check |
| [`code/figure.py`](code/figure.py) | the simulation in Figure 1 and the period in Section 5.4, in floating point; it proves nothing and writes `ringthree.tex` to the current folder |
| [`code/readme_figures.py`](code/readme_figures.py) | draws the pictures on this page, which are in [`assets/`](assets) |
| [`verify.sh`](verify.sh) | runs the two proof programs |

The animation shows the run in Figure 1 of the paper. It starts at the table with equal values and uses the steps 20/(k + 2000)<sup>0.6</sup>. From the table q = 0 one would see nothing: the agent then stays in one state for far longer than the time shown.

## AI assistance

This work was developed with extensive assistance from Claude (Anthropic) in exploring proofs, finding examples, searching the literature, writing the verification programs, and drafting and editing the manuscript. The author is responsible for all statements and proofs. This work has not been peer reviewed. External reviews, corrections, and comments are very welcome.

## License

The code in `code/` and `verify.sh` is under the MIT License. All rights to the manuscript, its LaTeX sources, the PDF and the pictures in `assets/` are reserved. See [`LICENSE`](LICENSE).
