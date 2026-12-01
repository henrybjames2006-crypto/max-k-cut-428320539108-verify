# Verification of OpenProblems `problem:428320539108`

Independent computational verification of the disproof of **Conjecture 4.1** in:

- D. Madeo, C. Mocenni, G. Palma, and S. Rinaldi, *"Optimal colorings of Max $k$-Cut game"*, *Pure Mathematics and Applications* **30**(1), pp. 82–89 (2022), [DOI: 10.2478/puma-2022-0013](https://doi.org/10.2478/puma-2022-0013).

## Resolution Status (`settled_elsewhere`)

- **$k = 2$ (True):** Every optimal coloring of the Max 2-Cut game is a strong equilibrium (even for weighted graphs), proved by L. Gourvès and J. Monnot, *"On strong equilibria in the Max Cut game"*, *WINE 2009*, LNCS 5929, pp. 608–615 ([DOI: 10.1007/978-3-642-10841-9_62](https://doi.org/10.1007/978-3-642-10841-9_62)).
- **$k \ge 3$ (Disproved):** Disproved for every $k \ge 3$ by Hritiz Gogoi, *"Social Optimality Does Not Imply Coalitional Stability in Unweighted Max-$k$-Cut Games"* ([arXiv:2610.04948](https://arxiv.org/abs/2610.04948), October 4, 2026, Theorem 2), which constructs a finite, simple, connected, unweighted graph $G_k$ on $16 + 25k$ vertices admitting an optimal $k$-coloring $\sigma$ with a 16-vertex strong deviation $(Q, \tau)$ to another optimal coloring $\tau$.

## What Is Verified Here

Both `verify_428320539108.cpp` (C++17) and `verify_428320539108.py` (Python 3, standard library only) verify from scratch for $k \in \{3, 4, 5, 6\}$:

1. **Graph properties**: $G_k$ is simple, connected, unweighted, with $|V(G_k)| = 16 + 25k$ and $|E(G_k)| = 625\binom{k}{2} + 96k - 108$.
2. **Strong deviation**: $\sigma$ and $\tau$ agree on all $25k$ anchor vertices, differ on all 16 core vertices $Q$, achieve $M(\sigma) = M(\tau) = 24$ monochromatic edges ($M_Q: 16 \to 0$), and every $v \in Q$ strictly gains $+1$ utility.
3. **Global optimality certification**: Combined with Lemma 3 (conflict gap $\ge 25$ for $K_{25,\dots,25}$) and Lemma 4 (verified directly per core vertex: every forbidden color incurs $6$ anchor conflicts while the better allowed color incurs $\le 5$), exhaustive enumeration of all $2^{16} = 65{,}536$ allowed core colorings confirms $\min M(\rho) = 24$ (and independently confirms Lemma 5's $5 \times 5$ lower-bound table $L(x,y) \ge 24$).
4. **Subset minimality along $\sigma \to \tau$**: For $k=3$, confirms no proper nonempty subset of $Q$ strongly deviates along $\sigma \to \tau$.

## Run Locally

```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror verify_428320539108.cpp -o verify && ./verify
python3 verify_428320539108.py
```
